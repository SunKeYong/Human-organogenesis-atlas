"""提取 HAR 内 hg38 与 panTro6 的单碱基差异，计算 gnomAD 五组最低参考碱基频率。

在集群 Base 环境运行
    /miniconda3/bin/python -B HAR_variation_info.py

默认从两套 FASTA 和 chain 重新提取位点，使用已有 gnomAD v4.1 计数。
指定 --download-gnomad 可直接从公开数据源获取计数。详见 harfreq/README.md。
"""

import argparse
import csv
import hashlib
import os
from collections import defaultdict
from pathlib import Path

from harfreq.alignment import call
from harfreq.frequency import GROUPS, annotate, ref_frequency


# 1. 输入和输出目录
ROOT = Path("/home/sunkeyong/Multispecies_analysis/HAR_and_HAQERs")
PROJECT = Path(__file__).resolve().parent.parent
OUTPUT = PROJECT / "Ckeck_list5" / "HAR_variation_info.tsv"

# 对应本项目的两份 gnomAD 计数表。缺失的等位记录会影响频率，先核实文件完整性。
ALLELES_SHA256 = "42db743a078e0e96ce8a9b6c57f2f9189bf4cffcafd4f6165d9082430dc6c97d"
AN_SHA256 = "47fbacd6e1af88ac49cee626ff4e282910a6aa400b5bd94204aee7380345191c"
PUBLISHED_SHA256 = "1bbf044fadf1037aff8271ee4c1916d6c1955e132d91db5d23be06283a691275"


def read_counts(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"gnomAD 计数文件与本项目原始版本不一致，请核对 {path}")
    with path.open(encoding="utf-8", newline="") as file:
        yield from csv.DictReader(file, delimiter="\t")


# 2. 从本项目保存的 gnomAD v4.1 Genomes 计数重新计算 REF_FREQ
def local_frequency(calls, folder):
    numbers = {}
    for row in read_counts(folder / "gnomAD.v4.1.genomes.all_sites_AN.tsv", AN_SHA256):
        key = row["chr"], int(row["pos"])
        numbers[key] = [int(row[g]) if row[g] not in ("NA", ".", "") else 0 for g in GROUPS]

    # 只在相同的一组位点上复用定向提取的计数表。
    positions = {(chrom, pos) for chrom, sites in calls.items() for pos in sites}
    if positions != set(numbers):
        raise ValueError("当前位点与本地 gnomAD 计数表不一致，请核对输入或使用 --download-gnomad。")

    # 同一位置可有多个 ALT。全部 PASS SNV 都参与计算，包括与黑猩猩碱基不同的 ALT。
    alleles = defaultdict(dict)
    for row in read_counts(folder / "gnomAD.v4.1.genomes.alleles.tsv", ALLELES_SHA256):
        if row["FILTER"] != "PASS" or row["type"] != "SNV":
            continue
        chrom, pos, alt = row["chr"], int(row["pos"]), row["ALT"]
        key = chrom, pos
        if row["REF"] != calls[chrom][pos][0] or alt in alleles[key]:
            raise ValueError(f"参考碱基不一致或 ALT 重复，位置 {chrom}:{pos}")
        alleles[key][alt] = {
            f"{field}_{g}": row[f"{g}_{field}"] for g in GROUPS for field in ("AC", "AN")
        }

    # 每组计算 1 - Σ(AC/AN)，取五组最小值。任一组缺少有效 AN 时保留位点并记为点号。
    return {key: ref_frequency(an, alleles[key]) for key, an in numbers.items()}


def main():
    os.umask(0o022)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="HAR_and_HAQERs 输入目录")
    parser.add_argument("--out", type=Path, default=OUTPUT, help="输出的九列 TSV 路径")
    parser.add_argument("--download-gnomad", action="store_true", help="从公开 gnomAD v4.1 重新提取计数")
    args = parser.parse_args()

    # 3. 逐个 HAR 比较参考序列。仅保留在同一条 chain 上覆盖率达到 99% 的区间。
    source = args.root / "HAR_Variants_Calling"
    genome = args.root / "Ape_Genome"
    _, calls = call(
        source / "HAR.merged.sort.unique.merged.hg38.bed",
        genome / "Genome_files/human_hg38.fa",
        genome / "Genome_files/panTro6.fa",
        genome / "chain_files/hg38ToPanTro6.over.chain",
    )
    n = sum(len(sites) for sites in calls.values())
    print(f"符合条件的单碱基差异共 {n:,} 个", flush=True)

    # 4. 注释人群频率。两条路径共用同一套频率计算规则，不设置频率阈值。
    if args.download_gnomad:
        cache = args.out.parent / "gnomAD_v4.1_cache"
        frequencies = annotate(cache, calls, workers=8)
    else:
        folder = source / "hg38_vs_panTro6/minMatch/0.99/gnomAD_v4.1_genomes/results"
        frequencies = local_frequency(calls, folder)

    # 5. 生成发布表。POS 从 1 开始，REF 为人，ALT 为按人正链定向的黑猩猩碱基。
    lines = ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tREF_FREQ\n"]
    for chrom, sites in calls.items():
        for pos, (ref, alt, info) in sites.items():
            freq = frequencies[chrom, pos]
            lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t{info}\t{freq}\n")

    # 6. 对照原发布表的校验值。已有同名文件若内容不同，请另选输出路径。
    content = "".join(lines).encode("utf-8")
    digest = hashlib.sha256(content).hexdigest()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.out.exists():
        if args.out.read_bytes() != content:
            raise FileExistsError(f"已有不同内容的文件，请用 --out 另存。{args.out}")
    else:
        with args.out.open("xb") as file:
            file.write(content)
    print(f"输出文件 {args.out}")
    print(f"REF_FREQ 缺失 {sum(v == '.' for v in frequencies.values()):,} 个")
    print(f"SHA-256 {digest}")
    print("与原发布表逐字节一致" if digest == PUBLISHED_SHA256 else "与原发布表不同，请核对输入版本")


if __name__ == "__main__":
    main()
