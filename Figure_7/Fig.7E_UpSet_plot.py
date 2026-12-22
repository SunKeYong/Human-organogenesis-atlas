#!/usr/bin/env python3
"""Fig. 5B 风格的 UpSet 图，比较 GWAS 变异与 ENCODE、Zhang 和 HE cCRE 的交集。

完整运行   python3 plot_Fig5B_3CRE.py              （需要 bedtools 和 matplotlib）
仅重画图   python3 plot_Fig5B_3CRE.py --plot-only  （只需 matplotlib 和汇总表）

默认读取 hg38 输入，在脚本所在目录生成逐变异归属表、8 组互斥交集表及 PDF/SVG/PNG。
"""
import argparse
import csv
import gzip
import os
import subprocess
import tempfile
from collections import Counter
from itertools import product
from pathlib import Path

os.umask(0o022)

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

# 1. 输入路径及图中显示的名称。修改标签不影响表格中的列名。
HUMAN = Path("/home/sunkeyong/Human_em")
ROOT = HUMAN / "GWAS_analysis/UpSet_plot"
VARIANTS = ROOT / "GWAS_variants_Final.tsv"
ENCODE_BED = ROOT / "GRCh38-cCREs.V4.filter.bed"
ZHANG_BED = ROOT / "ZhangKai_cell.filter.bed"
HE_CSV = (HUMAN / "sub_grep_analysi/Data_analysis/ArchR_For_Evo_Motif"
          / "Peak_file_save/HE_Peak_anno_meta.csv")
OUT = Path(__file__).resolve().parent
STEM = OUT / "Fig5B_3CRE"
MEMBERSHIP = OUT / "variant_membership_3CRE.tsv.gz"
NAMES = ("ENCODE", "Zhang", "HE")
LABELS = ("ENCODE cCREs", "Zhang et al. cCREs", "HE cCREs (this study)", "No cCRE overlap")
FIG_MM = (96, 70)
DPI = 600


# 2. 将单碱基变异和 HE 区间统一为 0-based、左闭右开的 BED 坐标。
def prepare_beds(work):
    snv_bed, he_bed = work / "variants.bed", work / "HE.bed"
    with VARIANTS.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise ValueError("变异表为空")
    seen = set()
    bases = set("ACGT")
    with snv_bed.open("w") as out:
        for row in rows:
            chrom, pos = row["chrom"], int(row["pos"])
            ref, alt, vid = row["ref"], row["alt"], row["variant_id"]
            if pos < 1 or ref not in bases or alt not in bases or ref == alt:
                raise ValueError(f"预期为单碱基变异，请检查 {vid}")
            if vid != f"{chrom}:{pos}:{ref}:{alt}" or (chrom, pos) in seen:
                raise ValueError(f"变异编号与坐标不符或坐标重复，请检查 {vid}")
            seen.add((chrom, pos))
            out.write(f"{chrom}\t{pos - 1}\t{pos}\t{vid}\n")

    # 本项目的 HE 文件已经是 BED 坐标，不能再对 start 减 1。
    with HE_CSV.open(newline="") as fh, he_bed.open("w") as out:
        reader = csv.reader(fh)
        header = next(reader)
        c, s, e = [header.index(key) for key in ("chr", "start", "end")]
        for row in reader:
            start, end = int(row[s]), int(row[e])
            if start < 0 or end - start != 501:
                raise ValueError(f"HE 第 {reader.line_num} 行坐标异常，预期峰宽为 501 bp")
            out.write(f"{row[c]}\t{start}\t{end}\n")
    return rows, snv_bed, he_bed


# 3. 重叠至少 1 bp，不限制链方向。同一变异命中同一来源的多个峰时只计一次。
def intersect(cre_bed, snv_bed):
    cmd = ["bedtools", "intersect", "-a", str(cre_bed), "-b", str(snv_bed),
           "-wa", "-wb", "-nonamecheck"]
    lines = subprocess.check_output(cmd, text=True).splitlines()
    return {line.rsplit("\t", 1)[1] for line in lines}  # 最后一列是 variant_id


def group_name(mask):
    return " + ".join(key for key, hit in zip(NAMES, mask) if hit) or "None"


def compute():
    with tempfile.TemporaryDirectory(dir=OUT) as folder:
        work = Path(folder)
        work.chmod(0o755)
        rows, snv_bed, he_bed = prepare_beds(work)
        hits = [intersect(bed, snv_bed) for bed in (ENCODE_BED, ZHANG_BED, he_bed)]

    # 三个标记依次为 ENCODE、Zhang、HE。HE_CRE 只用于核对，不用于筛选。
    masks = [tuple(int(row["variant_id"] in ids) for ids in hits) for row in rows]
    mismatch = sum(row["HE_CRE"] != str(m[2]) for row, m in zip(rows, masks))
    if mismatch:
        raise ValueError(f"有 {mismatch} 个变异的 HE 交集与输入列 HE_CRE 不一致")
    counts = Counter(masks)
    order = sorted(product((0, 1), repeat=3), key=lambda m: (-counts[m], m))
    for j, name in enumerate(NAMES):
        if sum(counts[m] for m in order if m[j]) != len(hits[j]):
            raise ValueError(f"{name} 的总数与交集表不符")
        print(f"{name}  {len(hits[j]):,}")

    fields = ("source_index", "variant_id", "chrom", "pos", "ref", "alt", "input_label", "HE_CRE")
    with gzip.open(MEMBERSHIP, "wt", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow([*fields, *NAMES, "intersection_3CRE"])
        for row, m in zip(rows, masks):
            writer.writerow([*(row[k] for k in fields), *m, group_name(m)])

    # 每个变异唯一归入一列。None 表示三套 cCRE 都没有命中。
    with STEM.with_suffix(".tsv").open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["column", "intersection", *NAMES, "None", "n_variants", "percent"])
        for i, m in enumerate(order, 1):
            n = counts[m]
            writer.writerow([i, group_name(m), *m, int(not any(m)), n, f"{100*n/len(rows):.6f}"])


# 4. 绘图只读取交集汇总表。上方为互斥交集数，左侧为每套注释的总命中数。
def draw(table):
    with table.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    sizes = [int(row["n_variants"]) for row in rows]
    masks = [tuple(int(row[k]) for k in (*NAMES, "None")) for row in rows]
    if len(rows) != 8 or {m[:3] for m in masks} != set(product((0, 1), repeat=3)):
        raise ValueError("汇总表应包含三套注释的 8 种互斥组合")
    if min(sizes) < 0 or sum(sizes) == 0 or any(m[3] != int(not any(m[:3])) for m in masks):
        raise ValueError("请检查变异数和 None 列")
    totals = [sum(n * m[j] for n, m in zip(sizes, masks)) for j in range(4)]

    mpl.rcParams.update({"font.family": "sans-serif", "font.size": 6.7,
                         "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig = plt.figure(figsize=tuple(v / 25.4 for v in FIG_MM), dpi=DPI)
    width, height = fig.get_size_inches() * 72
    ax = fig.add_axes([0, 0, 1, 1], label="UpSet")
    ax.set(xlim=(0, width), ylim=(0, height))
    ax.set_axis_off()

    # 柱形和点阵共用一套以 pt 为单位的坐标，保证每列对齐。
    black = "#080808"
    left, right, pitch, set_end = 125.0, width - 4, 13.3, 55.0
    step = (right - left) / len(sizes)
    top = 4 + len(LABELS) * pitch
    row_y = [top - (j + 0.5) * pitch for j in range(4)]
    zero = top + 8.5
    # 保留原图的纵轴和横轴范围，计数超过原范围时自动增大上限。
    set_scale = (set_end - 27) / max(13000, max(totals))
    bar_height = 118.0
    scale = bar_height / max(7000, max(sizes))

    def line(x1, y1, x2, y2, weight=0.85):
        ax.plot([x1, x2], [y1, y2], color=black, linewidth=weight,
                solid_capstyle="butt", zorder=2)

    def box(x, y, w, h, color=black):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor="none"))

    def label(x, y, value, size=6.7, align="center", limit=None):
        artist = ax.text(x, y, value, ha=align, va="center", fontsize=size, color=black)
        if limit is not None:
            length = artist.get_window_extent(fig.canvas.get_renderer()).width * 72 / fig.dpi
            if length > limit:
                artist.set_fontsize(size * limit / length)

    for j, (name, y, n) in enumerate(zip(LABELS, row_y, totals)):
        if j % 2 == 0:
            box(26, y - pitch / 2, right - 26, pitch, "#F0F0F0")
        box(set_end - n * set_scale, y - 3.9, n * set_scale, 7.8)
        label(24.3, y, f"{n:,}", 6.6, "right", 21)
        label(left - 2.7, y, name, 6.55, "right", left - set_end - 5.5)

    y0 = top + 3
    line(27, y0, set_end, y0)
    for tick in (10000, 0):
        x = set_end - tick * set_scale
        line(x, y0, x, y0 + 3.1)
        label(x, y0 + 7.8, f"{tick:,}", 6.15)
    x0 = left - 2.4
    line(x0, zero, x0, zero + bar_height)
    for tick in (0, 2000, 4000, 6000):
        y = zero + tick * scale
        line(x0 - 3.6, y, x0, y)
        label(x0 - 5.5, y, f"{tick:,}", 6.6, "right")
    label((left - 18) / 2, zero + 66, f"{sum(sizes):,} variants", 10.6, limit=96)

    for i, (n, mask) in enumerate(zip(sizes, masks)):
        x = left + (i + 0.5) * step
        h = n * scale
        box(x - 0.29 * step, zero, 0.58 * step, h)
        label(x, zero + h + 6, str(n), 6.15, limit=step - 1)
        active = [y for y, hit in zip(row_y, mask) if hit]
        if len(active) > 1:
            line(x, min(active), x, max(active), 1.55)
        for y, hit in zip(row_y, mask):
            ax.add_patch(Circle((x, y), radius=3.97 if hit else 3.97 * 0.89,
                                facecolor=black if hit else "#CECECE",
                                edgecolor="none", zorder=3 if hit else 1.5))
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plot-only", action="store_true", help="直接使用已有的 Fig5B_3CRE.tsv 重画")
    if not parser.parse_args().plot_only:
        compute()
    fig = draw(STEM.with_suffix(".tsv"))
    for ext in (".pdf", ".svg", ".png"):
        fig.savefig(STEM.with_suffix(ext), dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"结果已保存到 {OUT}")


if __name__ == "__main__":
    main()
