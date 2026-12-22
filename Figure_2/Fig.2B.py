#!/usr/bin/env python3

# ------------------------------------------------------------
# 1. 加载软件包
# ------------------------------------------------------------

import os
import csv
import gzip

import numpy as np
import pyBigWig

from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

os.umask(0o022)


# ------------------------------------------------------------
# 2. 设置工作路径
# ------------------------------------------------------------

project = Path(
    "/home/sunkeyong/Human_em/Process_data_for_publish"
)

input_dir = project / "Files"

output_dir = project / "Ckeck_list16" / "phyloP100way_profile"

output_dir.mkdir(parents=True, exist_ok=True)

os.chdir(output_dir)


# 输入文件

BW = input_dir / "hg38.phyloP100way.bw"

META = input_dir / "HE_Peak_anno_meta.csv"


# ------------------------------------------------------------
# 3. 设置计算参数
# ------------------------------------------------------------

GROUPS = [
    "Promoter",
    "Exonic",
    "Intronic",
    "Distal",
    "Shuffle"
]

# 随机种子
SEED = 1601

# 每个 peak 的长度
WIDTH = 501

# 每次读取 4 Mb 基因组区域
BLOCK = 4_000_000

# 并行计算使用的进程数
WORKERS = 4


# ------------------------------------------------------------
# 4. 生成 Shuffle 背景区域
# ------------------------------------------------------------
#
# 每个真实 cCRE 对应一个随机背景区域
#
# 背景区域满足以下条件
# 1. 位于相同染色体
# 2. 长度同样为 501 bp
# 3. 不与任何真实 cCRE 重叠
# 4. 随机起点不重复
#
# 不同背景区域之间允许部分重叠
# ------------------------------------------------------------

def shuffle(chrom_len, starts, seed):

    # 获取真实 peak 之间的空白区域

    left = np.r_[
        0,
        np.maximum.accumulate(starts + WIDTH)
    ]

    right = np.r_[
        starts,
        chrom_len
    ]


    # 计算每个空白区域可以放置多少个随机起点

    choices = np.maximum(
        right - left - WIDTH + 1,
        0
    )

    cumulative = np.cumsum(choices)


    # 设置随机种子

    rng = np.random.default_rng(seed)


    # 随机抽取与真实 peak 数量相同的背景区域

    ranks = rng.choice(
        int(cumulative[-1]),
        size=len(starts),
        replace=False
    )


    # 将随机编号转换为染色体坐标

    gap = np.searchsorted(
        cumulative,
        ranks,
        side="right"
    )

    control = (
        left[gap]
        + ranks
        - (cumulative[gap] - choices[gap])
    )

    control.sort()


    # 检查背景区域是否与真实 peak 重叠

    j = np.searchsorted(
        starts,
        control + WIDTH,
        side="left"
    )

    assert np.all(left[j] <= control)

    assert np.all(np.diff(control) > 0)

    assert control[0] >= 0

    assert control[-1] + WIDTH <= chrom_len

    return control


# ------------------------------------------------------------
# 5. 按染色体提取 phyloP100way 信号
# ------------------------------------------------------------

def process(args):

    chrom, annotated, seed = args


    # 打开 bigWig 文件

    bw = pyBigWig.open(str(BW))


    # 获取当前染色体长度

    length = bw.chroms(chrom)


    # 获取真实 peak 的起点和区域分类

    starts, group = np.asarray(
        sorted(annotated),
        dtype=np.int64
    ).T


    # 检查坐标

    if length is None or starts[0] < 0 or starts[-1] + WIDTH > length:

        raise ValueError(
            "Bad reference coordinates: " + chrom
        )

    if np.any(np.diff(starts) <= 0):

        raise ValueError(
            "Repeated peak on " + chrom
        )


    # --------------------------------------------------------
    # 6. 生成当前染色体的 Shuffle 区域
    # --------------------------------------------------------

    control = shuffle(
        length,
        starts,
        seed
    )


    # 合并真实 peak 和 Shuffle peak

    starts = np.r_[
        starts,
        control
    ]

    group = np.r_[
        group,
        np.full(len(control), 4, dtype=int)
    ]


    # 按染色体坐标排序

    order = np.argsort(starts)

    starts = starts[order]

    group = group[order]


    # --------------------------------------------------------
    # 7. 初始化统计矩阵
    # --------------------------------------------------------

    # 每组的 peak 数量

    n = np.bincount(
        group,
        minlength=5
    )


    # 完全没有 phyloP 信号的 peak 数量

    n_none = np.zeros(
        5,
        dtype=np.int64
    )


    # 逐碱基信号总和
    # 5 个分组 × 501 个碱基

    base_sum = np.zeros(
        (5, WIDTH)
    )


    # 每个碱基位置具有有效信号的 peak 数量

    base_n = np.zeros(
        (5, WIDTH),
        dtype=np.int64
    )


    # 10 bp 分箱后的信号总和
    # 5 个分组 × 50 个 bins

    bin_sum = np.zeros(
        (5, 50)
    )


    # 每个 bin 具有有效信号的 peak 数量

    bin_n = np.zeros(
        (5, 50),
        dtype=np.int64
    )


    # 每个 bin 中具有有效信号的碱基数量

    bin_bp = np.zeros(
        (5, 50),
        dtype=np.int64
    )


    # --------------------------------------------------------
    # 8. 分块读取 bigWig 文件
    # --------------------------------------------------------

    for lo in range(0, length, BLOCK):

        # 当前基因组区间内的 peak

        i, j = np.searchsorted(
            starts,
            [lo, lo + BLOCK]
        )

        if i == j:
            continue


        # 当前需要读取的基因组坐标范围

        a = int(starts[i])

        b = int(starts[j - 1] + WIDTH)


        # 读取原始逐碱基 phyloP100way 信号

        seq = bw.values(
            chrom,
            a,
            b,
            numpy=True
        )

        if seq.size != b - a or np.isinf(seq).any():

            raise ValueError(
                (chrom, a, b)
            )


        # ----------------------------------------------------
        # 9. 分别计算五个分组
        # ----------------------------------------------------

        for g in range(5):

            # 获取当前分组的 peak 起点

            pos = starts[i:j][group[i:j] == g] - a

            if not len(pos):
                continue


            # 提取每个 peak 的全部 501 bp 信号
            #
            # 每行代表一个 peak
            # 每列代表一个相对位置
            # 从 -250 bp 到 +250 bp

            v = seq[
                pos[:, None] + np.arange(WIDTH)
            ]


            # 判断哪些碱基具有有效信号

            valid = np.isfinite(v)


            # 统计完全没有覆盖的 peak

            n_none[g] += (
                ~valid.any(axis=1)
            ).sum()


            # 缺失值在求和时暂时设为 0
            # 后续计算平均值时不计入分母

            v[~valid] = 0.0


            # ------------------------------------------------
            # 10. 计算逐碱基的平均保守性信号
            # ------------------------------------------------

            base_sum[g] += v.sum(
                axis=0,
                dtype=np.float64
            )

            base_n[g] += valid.sum(
                axis=0
            )


            # ------------------------------------------------
            # 11. 计算每 10 bp 的平均保守性信号
            # ------------------------------------------------
            #
            # 取中心附近 500 bp
            # [-250, 250)
            #
            # 每 10 bp 一个 bin
            # 共 50 个 bins
            # ------------------------------------------------

            # 每个 peak 的每个 bin 中有效碱基数量

            cnt = valid[:, :500].reshape(
                -1, 50, 10
            ).sum(axis=2)


            # 每个 peak 的每个 bin 中信号总和

            val = v[:, :500].reshape(
                -1, 50, 10
            ).sum(
                axis=2,
                dtype=np.float64
            )


            # 先计算每个 peak 在每个 bin 内的平均分数

            np.divide(
                val,
                cnt,
                out=val,
                where=cnt > 0
            )


            # 再对所有 peak 的平均分数进行累加

            bin_sum[g] += val.sum(axis=0)


            # 每个 bin 中有效的 peak 数量

            bin_n[g] += (
                cnt > 0
            ).sum(axis=0)


            # 每个 bin 中有效的碱基总数

            bin_bp[g] += cnt.sum(axis=0)


    bw.close()


    # 返回当前染色体的计算结果

    return (
        chrom,
        control,
        n,
        n_none,
        base_sum,
        base_n,
        bin_sum,
        bin_n,
        bin_bp
    )


# ------------------------------------------------------------
# 12. 读取 HE_Peak_anno_meta.csv
# ------------------------------------------------------------

def main():

    regions = defaultdict(list)


    # 仅读取坐标和 ArchR_peakType
    # 不使用之前保存的 phyloP100way 分数

    with META.open(newline="") as f:

        rd = csv.reader(f)

        header = next(rd)

        a, b, c, d = [
            header.index(k)
            for k in (
                "chr",
                "start",
                "end",
                "ArchR_peakType"
            )
        ]


        for row in rd:

            start = int(row[b])

            end = int(row[c])

            peak_type = row[d]

            if end - start != WIDTH or peak_type not in GROUPS[:4]:

                raise ValueError(row[:5])


            regions[row[a]].append(
                (
                    start,
                    GROUPS.index(peak_type)
                )
            )


    # --------------------------------------------------------
    # 13. 按染色体分配计算任务
    # --------------------------------------------------------

    jobs = [

        (
            chrom,
            regions[chrom],
            SEED + i
        )

        for i, chrom in enumerate(
            sorted(regions)
        )

    ]


    totals = None


    # --------------------------------------------------------
    # 14. 并行计算所有染色体
    # --------------------------------------------------------

    with ProcessPoolExecutor(max_workers=WORKERS) as pool, \
         gzip.open("Shuffle.hg38.bed.gz", "wt", compresslevel=4) as bed, \
         open("chromosome_counts.csv", "w", newline="") as f:

        writer = csv.writer(
            f,
            lineterminator="\n"
        )

        writer.writerow(
            ["chr", "seed"] + GROUPS
        )


        for i, res in enumerate(
            pool.map(process, jobs)
        ):

            chrom, ctrl, *arrays = res


            # 保存 Shuffle 区域的 BED 坐标

            for start in ctrl:

                bed.write(
                    f"{chrom}\t{start}\t{start + WIDTH}\n"
                )


            # 保存每条染色体的 peak 数量

            writer.writerow(
                [chrom, SEED + i, *arrays[0]]
            )

            print(
                chrom,
                len(ctrl),
                flush=True
            )


            # 合并所有染色体的结果

            if totals is None:

                totals = arrays

            else:

                for dest, value in zip(totals, arrays):

                    dest += value


    (
        n,
        none,
        base_sum,
        base_n,
        bin_sum,
        bin_n,
        bin_bp

    ) = totals


    # --------------------------------------------------------
    # 15. 保存每个分组的统计结果
    # --------------------------------------------------------

    with open(
        "group_counts.csv",
        "w",
        newline=""
    ) as f:

        w = csv.writer(
            f,
            lineterminator="\n"
        )

        w.writerow([
            "Group",
            "N_regions",
            "N_no_coverage_501bp",
            "N_with_signal",
            "N_center_covered"
        ])


        for g, name in enumerate(GROUPS):

            w.writerow([
                name,
                n[g],
                none[g],
                n[g] - none[g],
                base_n[g, 250]
            ])


    # --------------------------------------------------------
    # 16. 保存逐碱基 phyloP100way 计算结果
    # --------------------------------------------------------

    with open(
        "phyloP100way.1bp.csv",
        "w",
        newline=""
    ) as f:

        w = csv.writer(
            f,
            lineterminator="\n"
        )

        w.writerow([
            "Group",
            "Position_bp",
            "Mean_phyloP100way",
            "N_covered",
            "N_total"
        ])


        for g, name in enumerate(GROUPS):

            for j in range(WIDTH):

                w.writerow([
                    name,
                    j - 250,
                    base_sum[g, j] / base_n[g, j],
                    base_n[g, j],
                    n[g]
                ])


    # --------------------------------------------------------
    # 17. 保存 10 bp 分箱的 phyloP100way 计算结果
    # --------------------------------------------------------

    with open(
        "phyloP100way.10bp.csv",
        "w",
        newline=""
    ) as f:

        w = csv.writer(
            f,
            lineterminator="\n"
        )

        w.writerow([
            "Group",
            "Start_bp",
            "End_bp_exclusive",
            "Position_bp",
            "Mean_phyloP100way",
            "N_covered",
            "N_total",
            "Covered_bp"
        ])


        for g, name in enumerate(GROUPS):

            for j in range(50):

                left = j * 10 - 250

                w.writerow([
                    name,
                    left,
                    left + 10,
                    left + 5,
                    bin_sum[g, j] / bin_n[g, j],
                    bin_n[g, j],
                    n[g],
                    bin_bp[g, j]
                ])


    print("Finished")


# ------------------------------------------------------------
# 18. 开始运行
# ------------------------------------------------------------

if __name__ == "__main__":

    main()