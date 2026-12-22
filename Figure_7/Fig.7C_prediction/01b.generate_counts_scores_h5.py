
"""
Generate ChromBPNet attribution h5 for FiNeMo

Input:
    HAR/hCONDEL variants
    hg38 fasta
    ChromBPNet count models

Output:
    ChromBPNet style h5:

    raw/seq
    shap/seq
    projected_shap/seq

"""

import os
import sys
import h5py
import numpy as np
import pandas as pd
import argparse

from tqdm import tqdm
from pyfaidx import Fasta

import torch

from bpnetlite import BPNet
from bpnetlite.bpnet import CountWrapper
from bpnetlite.attribute import deep_lift_shap

from tangermeme.utils import one_hot_encode

sys.path.append("/home/oulin/HDMA/code/03-chrombpnet")

from tangermeme_utils.eval import summarize_across_folds

INPUTLEN = 2114
OUTPUTLEN = 1000

DNA = set("ACGT")

# =====================================================
# Clean DNA
# =====================================================
def clean_dna(seq):
    seq = str(seq).strip().upper()
    bad = sorted(set(seq) - DNA)
    if bad:
        return None, bad
    return seq, None

# =====================================================
# One hot encode batch
# =====================================================

def encode_batch(seq_list, device):
    x = torch.stack(
        [one_hot_encode(s).type(torch.float32) for s in seq_list],
        dim=0
    )
    return x.to(device)

# =====================================================
# Generate mutant sequence
# =====================================================

def make_alt_sequence(hg38,var,inputlen):

    """
    Generate ALT sequence centered on variant
    support:
        SNV
        insertion
        deletion
    """

    chrom = var["chr"]
    pos = int(var["pos"])-1
    ref = var["ref"]
    alt = var["alt"]
    ref_seq = str(hg38[chrom][pos-inputlen//2:pos+inputlen//2]).upper()
    ref_len=len(ref)

    assert (
        ref_seq[inputlen//2:inputlen//2+ref_len]==ref), (
        "Reference allele mismatch",
        chrom,
        pos,
        ref,
        ref_seq[inputlen//2:inputlen//2+ref_len]
    )

    alt_len=len(alt)
    delta = alt_len-ref_len
    right_end = (pos-inputlen//2+inputlen-delta)
    alt_seq = (ref_seq[:inputlen//2]+alt+str(hg38[chrom][pos+ref_len:right_end])).upper()

    assert len(alt_seq)==inputlen, (
        "ALT length error",
        len(alt_seq)
    )

    return alt_seq

# =====================================================
# Load variants
# =====================================================

def load_variants(path):

    df=pd.read_csv(
        path,
        sep="\t"
    )

    required=["chr","pos","ref","alt"]

    for c in required:
        if c not in df.columns:
            raise ValueError(
                f"Missing column {c}"
            )
    
    if "variant_id" not in df.columns:
        df["variant_id"] = (
            df["chr"].astype(str)
            + ":"
            + df["pos"].astype(str)
            + "_"
            + df["ref"].astype(str)
            + ">"
            + df["alt"].astype(str)
        )
    return df
# =====================================================
# Load models
# =====================================================

def load_models(model_paths, device):

    models=[]
    for path in model_paths:
        model=CountWrapper(BPNet.from_chrombpnet(filename=path))
        model.to(device)
        model.eval() #PyTorch 模型切换到 evaluation mode（推理模式）。告诉模型现在不要训练了，而是进行预测或解释
        models.append(model)

    return models

# =====================================================
# Attribution
# =====================================================

def calculate_shap(X,models,device,batch_size):

    """
    X: N x 4 x 2114
    return: N x 4 x 2114
    """

    fold_attrs=[]
    for i,model in enumerate(models):
        print(f"Processing fold {i}")

        attrs=[]
        for j in tqdm(range(0,len(X),batch_size)): #tqdmd 的作用：显示进度条
            batch = X[j:j+batch_size].to(device)
            attr = deep_lift_shap(model,batch,random_state=0)
            attrs.append(attr.detach().cpu()) #detach()切断计算图变成普通tensor；cpu()移动到cpu

        attrs=torch.cat(attrs,dim=0) #把不同batch的结果按照第0维（样本数量）拼起来
        fold_attrs.append(attrs)

    # average folds
    fold_attrs=torch.stack(fold_attrs,dim=0) #每个fold结果N x 4 x 2114, stack得到 5 x N x 4 x 2114
    shap_mean,_=summarize_across_folds(fold_attrs)

    return shap_mean

# =====================================================
# Save h5
# =====================================================

def save_finemo_h5(outfile,X,shap):
    X=X.cpu().numpy()
    shap=shap.cpu().numpy()
    projected = (shap*X)

    with h5py.File(outfile,"w") as f:

        f.create_dataset("raw/seq",data=X.astype(np.int8),compression="gzip") #create_dataset()创建group：raw和dataset：seq
        f.create_dataset("shap/seq",data=shap.astype(np.float16),compression="gzip")
        f.create_dataset("projected_shap/seq",data=projected.astype(np.float16),compression="gzip")

# =====================================================
# 生成与 H5 严格一一对应的 narrowPeak
# =====================================================
def save_variant_narrowpeak(path, valid_variants,region_width=OUTPUTLEN):
    summit=region_width//2
    with open(path, "w") as f:
        for v in valid_variants:
            pos0 = int(v["pos"]) - 1
            # 以 variant 为中心的 1000 bp region
            start = pos0 - summit
            end = pos0 + summit
            fields = [
                v["chr"],            # chrom
                start,               # start
                end,                 # end
                v["variant_id"],     # name
                ".",                 # score
                ".",                 # strand
                ".",                 # signalValue
                ".",                 # pValue
                ".",                 # qValue
                summit                # summit relative to start
            ]
            f.write("\t".join(map(str, fields)) + "\n")

# =====================================================
# Main
# =====================================================

def main(args):

    device=torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print("Device:",device)

    # genome
    hg38=Fasta(args.genome)

    # variants
    variants=load_variants(args.variants)
    print("Variants:",len(variants))

    # generate sequences
    seqs=[]
    valid_variants = []
    skipped=[]
    for i,row in tqdm(variants.iterrows(),total=len(variants),desc="Generating sequences"): #_占位符，表示行号是index，意思是不用index。total和desc是tqdm显示进度条的参数，total表示总数，desc就是description（描述）用于设置进度条前面的文字
        try:
            seq=make_alt_sequence(hg38,row,args.inputlen)
            seq,bad=clean_dna(seq)
            if seq is None:
                skipped.append({
                        "index":i,
                        "chr": row["chr"],
                        "pos": row["pos"],
                        "ref": row["ref"],
                        "alt": row["alt"],
                        "error":"non-ACGT",
                        "bad_base":",".join(bad)
                    }
                )
                continue
            seqs.append(seq)
            valid_variants.append({
                "chr": row["chr"],
                "pos": int(row["pos"]),
                "ref": row["ref"],
                "alt": row["alt"],
                "variant_id": str(i)+"_"+row["variant_id"]
            })
        except Exception as e:
            skipped.append(
            {
                "index":i,
                "chr":row["chr"],
                "pos":row["pos"],
                "ref":row["ref"],
                "alt":row["alt"],
                "error":str(e)
            }
            )
            continue

    print("Input variants:",len(variants))
    print("Generated sequences:",len(seqs))
    print("Skipped:",len(skipped))

    # one hot
    X = encode_batch(seqs,device)

    # load models
    print("Loading models...")
    models=load_models(args.models,device)

    # attribution
    shap = calculate_shap(X,models,device,args.batch_size)

    # save
    save_finemo_h5(args.output,X,shap)
    print("Finished:",args.output)

    save_variant_narrowpeak(
        args.output.replace(".h5",".variants.narrowPeak"),
        valid_variants
    )

    if skipped:
        pd.DataFrame(skipped).to_csv(
            args.output.replace(".h5",".skipped.tsv"),
            sep="\t",
            index=False
        )

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--variants",required=True,help="variant tsv")
    parser.add_argument("--genome",required=True,help="hg38 fasta")
    parser.add_argument("--models",nargs="+",required=True,help="ChromBPNet count model paths") #nargs="+"，允许输入多个model
    parser.add_argument("--output",required=True)
    parser.add_argument("--inputlen",type=int,default=2114)
    parser.add_argument("--batch_size",type=int,default=32)
    args=parser.parse_args()
    main(args)