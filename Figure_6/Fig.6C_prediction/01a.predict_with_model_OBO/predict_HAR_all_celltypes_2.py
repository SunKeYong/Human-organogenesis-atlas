#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Batch predict coordinate-defined variant effects across multiple ChromBPNet cell-type models.

Input variants table supported formats:

HAR format without header:
    HARsv2_0002    HARsv2_0002    chr1    3012119    A    G

Input celltypes table columns:
    celltype, model_dir, fold_template(optional)

Example:
nohup python predict_HAR_all_celltypes_batch.py \
  --variants HAR_variants.tsv \
  --celltypes celltypes.tsv \
  --genome-fa /path/to/hg38.fa \
  --outdir all_celltype_HAR_effects \
  --tangermeme-utils-path /home/oulin/HDMA/code/03-chrombpnet \
  --cuda-visible-devices 0 \
  --batch-size 64 \
  > predict_HAR_effect.log 2>&1 &
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta

INPUT_LEN = 2114
OUTPUT_LEN = 1000
LOCAL_START = 450
LOCAL_END = 550
DNA = set("ACGT")


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--variants", required=True)
    p.add_argument("--celltypes", required=True)
    p.add_argument("--genome-fa", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--tangermeme-utils-path", default=None)
    p.add_argument("--cuda-visible-devices", default=None)
    p.add_argument("--batch-size", type=int, default=64)
    p.add_argument("--n-folds", type=int, default=5)
    p.add_argument("--default-fold-template", default="fold_{fold}/models/chrombpnet_nobias.h5")

    # Internal column names used by downstream code
    p.add_argument("--chrom-col", default="chrom")
    p.add_argument("--pos-col", default="pos")
    p.add_argument("--ref-col", default="human")
    p.add_argument("--alt-col", default="chimp")
    p.add_argument("--id-col", default="HAR_id_1")

    # HAR pos is usually 1-based
    p.add_argument("--pos-base", type=int, choices=[0, 1], default=1)
    p.add_argument("--max-variants", type=int, default=None)
    return p.parse_args()


def read_table(path):
    sep = "," if str(path).endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep)


def read_variants(path, args):
    """
    Read HAR variants table without header.

    Input columns:
        HAR_id_1, HAR_id_2, chrom, pos, human, chimp

    Internally:
        ref = human
        alt = chimp
    """
    sep = "," if str(path).endswith(".csv") else "\t"

    df = pd.read_csv(
        path,
        sep=sep,
        header=None,
        names=["HAR_id_1", "HAR_id_2", "chrom", "pos", "chimp", "human"]
    )

    #df["chrom"]：来自输入文件固定解析出来的列，df[args.chrom_col]：给后续代码用的标准列，默认情况下两者名字一样，所以像是在原地覆盖，如果命令行指定了 --chrom-col chromosome，就会额外创建一列 chromosome
    df[args.chrom_col] = df["chrom"]
    df[args.pos_col] = df["pos"].astype(int)
    df[args.ref_col] = df["human"].astype(str).str.upper()
    df[args.alt_col] = df["chimp"].astype(str).str.upper()

    df[args.id_col] = (
        df["HAR_id_1"].astype(str)
        + "_"
        + df[args.chrom_col].astype(str)
        + "_"
        + df[args.pos_col].astype(str)
        + "_"
        + df[args.ref_col].astype(str)
        + ">"
        + df[args.alt_col].astype(str)
    )

    return df


def setup_model_imports(path):
    if path:
        sys.path.append(path)

    global BPNet, ChromBPNetWrapper, reshape_folds, one_hot_encode, tangermeme

    import tangermeme
    from tangermeme.utils import one_hot_encode
    from bpnetlite import BPNet
    from tangermeme_utils.wrappers import ChromBPNetWrapper, reshape_folds


def clean_dna(seq, name="seq"):
    seq = str(seq).strip().upper()
    bad = sorted(set(seq) - DNA)
    if bad:
        raise ValueError(f"{name} contains non-ACGT characters: {bad}")
    return seq


def pos_to_0based(pos, pos_base):
    pos = int(pos)
    return pos - 1 if pos_base == 1 else pos


def get_seq(genome, chrom, start0, end0):
    if start0 < 0:
        raise ValueError(f"start0 < 0: {chrom}:{start0}-{end0}")

    seq = str(genome[chrom][start0:end0]).upper()

    if len(seq) != end0 - start0:
        raise ValueError(f"wrong sequence length: {chrom}:{start0}-{end0}")

    return clean_dna(seq, "genome sequence")


def make_ref_alt_seq(row, genome, args):
    chrom = str(row[args.chrom_col])
    pos0 = pos_to_0based(row[args.pos_col], args.pos_base)
    ref = clean_dna(row[args.ref_col], "ref")
    alt = clean_dna(row[args.alt_col], "alt")

    center = INPUT_LEN // 2
    ref_len = len(ref)
    alt_len = len(alt)
    delta = alt_len - ref_len

    ref_start0 = pos0 - center
    ref_seq = get_seq(genome, chrom, ref_start0, ref_start0 + INPUT_LEN)

    genome_ref = ref_seq[center:center + ref_len]

    if genome_ref != ref:
        raise AssertionError(
            f"REF mismatch: genome={genome_ref}, table_ref={ref}, {chrom}:{pos0 + 1}"
        )

    right_end0 = ref_start0 + INPUT_LEN - delta
    right_flank = get_seq(genome, chrom, pos0 + ref_len, right_end0)

    alt_seq = ref_seq[:center] + alt + right_flank

    if len(alt_seq) != INPUT_LEN:
        raise AssertionError(f"ALT length {len(alt_seq)} != {INPUT_LEN}")

    return {
        "chr": chrom,
        "pos1": pos0 + 1,
        "ref": ref,
        "alt": alt,
        "ref_len": ref_len,
        "alt_len": alt_len,
        "genome_ref": genome_ref,
        "ref_seq": ref_seq,
        "alt_seq": alt_seq,
    }


def load_models(model_dir, celltype, fold_template, n_folds, device):
    models = []

    for fold in range(n_folds):
        model_path = os.path.join(
            model_dir,
            fold_template.format(fold=fold, celltype=celltype)
        )

        if not os.path.exists(model_path):
            raise FileNotFoundError(model_path)

        print(f"Loading: {model_path}", flush=True)

        model = ChromBPNetWrapper(BPNet.from_chrombpnet(filename=model_path))
        model.eval()
        model.to(device)

        models.append(model)

    return models


def encode_batch(seq_list, device):
    x = torch.stack(
        [one_hot_encode(s).type(torch.float32) for s in seq_list],
        dim=0
    )
    return x.to(device)


def jsd_from_probs(p, q, dim=-1, eps=1e-8):
    p = p / (p.sum(dim=dim, keepdim=True) + eps)
    q = q / (q.sum(dim=dim, keepdim=True) + eps)

    m = 0.5 * (p + q)

    kl_pm = torch.sum(
        p * (torch.log(p + eps) - torch.log(m + eps)),
        dim=dim
    )
    kl_qm = torch.sum(
        q * (torch.log(q + eps) - torch.log(m + eps)),
        dim=dim
    )

    return 0.5 * (kl_pm + kl_qm) / np.log(2)


def mean_per_sample(x, batch_size):
    dims = list(x.shape)

    if batch_size not in dims:
        raise RuntimeError(
            f"Cannot find batch dimension {batch_size} in tensor shape {dims}"
        )

    batch_dim = dims.index(batch_size) #找 batch 维度
    x = x.moveaxis(batch_dim, 0) #把 batch 维度挪到最前面

    return x.reshape(batch_size, -1).mean(dim=1) #reshape中-1 的意思是：剩下的维度自动合并。.mean(dim=1)，dim=1 表示沿着第 1 维求平均，得到每个 variant 一个平均值


def predict_batch(ref_seqs, alt_seqs, models, device):
    batch_size = len(ref_seqs)

    ref_ohe = encode_batch(ref_seqs, device)
    alt_ohe = encode_batch(alt_seqs, device)

    ref_pred_list, alt_pred_list = [], []

    with torch.no_grad():
        for model in models:
            ref_pred_list.append(tangermeme.predict.predict(model, ref_ohe))
            alt_pred_list.append(tangermeme.predict.predict(model, alt_ohe))

    ref_pred = reshape_folds(ref_pred_list)
    alt_pred = reshape_folds(alt_pred_list)

    l2fc = (alt_pred[1] - ref_pred[1]) / np.log(2)

    profile_jsd = jsd_from_probs(
        ref_pred[0],
        alt_pred[0],
        dim=-1
    )

    sign = torch.where(l2fc > 0, 1.0, -1.0)

    diff_local = (
        alt_pred[0][:, :, :, LOCAL_START:LOCAL_END].sum(axis=3)
        - ref_pred[0][:, :, :, LOCAL_START:LOCAL_END].sum(axis=3)
    )

    diff_1000bp = (
        alt_pred[0][:, :, :, :OUTPUT_LEN].sum(axis=3)
        - ref_pred[0][:, :, :, :OUTPUT_LEN].sum(axis=3)
    )

    return {
        "l2fc": mean_per_sample(l2fc, batch_size),
        "count_ref_ln": mean_per_sample(ref_pred[1], batch_size),
        "count_alt_ln": mean_per_sample(alt_pred[1], batch_size),
        "profile_jsd_mean": mean_per_sample(profile_jsd, batch_size),
        "profile_jsd_signed_mean": mean_per_sample(profile_jsd * sign, batch_size),
        "diff_local_mean": mean_per_sample(diff_local, batch_size),
        "diff_1000bp_mean": mean_per_sample(diff_1000bp, batch_size),
    }


def run_one_celltype(
    variants,
    genome,
    celltype,
    model_dir,
    fold_template,
    args,
    device,
    outdir
):
    print(f"\n=== Running celltype: {celltype} ===", flush=True)

    models = load_models(
        model_dir,
        celltype,
        fold_template,
        args.n_folds,
        device
    )

    results, skipped = [], []
    n = len(variants)

    for start in range(0, n, args.batch_size):
        end = min(start + args.batch_size, n)

        ref_batch, alt_batch, meta_batch = [], [], []

        for i, row in variants.iloc[start:end].iterrows():
            variant_id = row[args.id_col] if args.id_col in variants.columns else i

            try:
                seq_info = make_ref_alt_seq(row, genome, args)

                ref_batch.append(seq_info["ref_seq"])
                alt_batch.append(seq_info["alt_seq"])

                meta_batch.append({
                    "index": i,
                    "variant_id": variant_id,
                    "celltype": celltype,
                    "chr": seq_info["chr"],
                    "pos1": seq_info["pos1"],
                    "ref": seq_info["ref"],
                    "alt": seq_info["alt"],
                    "ref_len": seq_info["ref_len"],
                    "alt_len": seq_info["alt_len"],
                })

            except Exception as e:
                skipped.append({
                    "index": i,
                    "variant_id": variant_id,
                    "celltype": celltype,
                    "error_type": type(e).__name__,
                    "error": str(e),
                    "chr": row.get(args.chrom_col, None),
                    "pos": row.get(args.pos_col, None),
                    "ref": row.get(args.ref_col, None),
                    "alt": row.get(args.alt_col, None),
                })

        if ref_batch:
            metrics = predict_batch(
                ref_batch,
                alt_batch,
                models,
                device
            )

            for j, meta in enumerate(meta_batch):
                rec = dict(meta)

                for key, val in metrics.items():
                    rec[key] = round(val[j].item(), 6)

                results.append(rec)

        print(
            f"{celltype}: processed {end}/{n}, "
            f"success={len(results)}, skipped={len(skipped)}",
            flush=True
        )

    safe = str(celltype).replace("/", "_").replace(" ", "_")

    result_path = outdir / f"{safe}.variant_effects.csv"
    skipped_path = outdir / f"{safe}.skipped.csv"

    pd.DataFrame(results).to_csv(result_path, index=False)
    pd.DataFrame(skipped).to_csv(skipped_path, index=False)

    del models

    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    print(
        f"Done {celltype}: success={len(results)}, skipped={len(skipped)}",
        flush=True
    )

    return result_path


def main():
    args = parse_args()

    if args.cuda_visible_devices is not None:
        os.environ["CUDA_VISIBLE_DEVICES"] = str(args.cuda_visible_devices)

    torch.manual_seed(100)

    setup_model_imports(args.tangermeme_utils_path)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    print(f"Using device: {device}", flush=True)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    genome = Fasta(args.genome_fa)

    # Modified here: use read_variants instead of read_table
    variants = read_variants(args.variants, args)

    celltypes = read_table(args.celltypes)

    if args.max_variants is not None:
        variants = variants.iloc[:args.max_variants].copy()

    print(f"Variants: {variants.shape}", flush=True)
    print(f"Variant columns: {list(variants.columns)}", flush=True)
    print(f"Celltypes: {celltypes.shape[0]}", flush=True)

    result_paths = []

    for _, row in celltypes.iterrows():
        celltype = str(row["celltype"])
        model_dir = str(row["model_dir"])

        fold_template = (
            str(row["fold_template"])
            if "fold_template" in celltypes.columns
            else args.default_fold_template
        )

        result_paths.append(
            run_one_celltype(
                variants,
                genome,
                celltype,
                model_dir,
                fold_template,
                args,
                device,
                outdir
            )
        )

    dfs = [
        pd.read_csv(p)
        for p in result_paths
        if Path(p).exists()
    ]

    if dfs:
        pd.concat(
            dfs,
            ignore_index=True
        ).to_csv(
            outdir / "all_celltypes.variant_effects.long.csv",
            index=False
        )

    print("All done.", flush=True)


if __name__ == "__main__":
    main()