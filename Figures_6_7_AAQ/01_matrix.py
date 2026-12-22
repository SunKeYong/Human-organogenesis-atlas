"""从预测总表计算全量 |L2FC| × AAQ 矩阵，并列出参加 elbow 的变异。"""
from pathlib import Path
from common import name, inputs, cells, out, read_table
import numpy as np
import pandas as pd

# 1. 选择预测总表。n_variants 是每个亚型的变异数。
if name == "GWAS":
    gwas_dir = Path("/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/New_version_261207")
    prediction_file = gwas_dir / "all_celltype_Variants/all_celltypes.variant_effects.long.merged.csv"
    n_variants = 496197
elif name == "HAR":
    prediction_file = inputs / "HAR.variant_effects.long.merged.csv"
    n_variants = 16326
elif name == "hCONDEL":
    prediction_file = inputs / "hCONDEL.variant_effects.long.merged.csv"
    n_variants = 10032

# 2. 同一亚型在总表里连续排列。每次读一个亚型，避免一次载入整个 GWAS 文件。
print("读取", prediction_file, flush=True)
predictions = pd.read_csv(
    prediction_file,
    usecols=["index", "celltype", "variant_id", "chr", "pos1", "ref", "alt",
             "l2fc", "count_ref_ln", "count_alt_ln"],
    chunksize=n_variants,
    keep_default_na=False,
    float_precision="round_trip",
)

scores = {}
variants = None
expected_index = np.arange(n_variants)
best_score = np.full(n_variants, -1.0)
best_col = np.full(n_variants, len(cells))
best_l2fc = np.empty(n_variants)
best_aaq = np.empty(n_variants)

for df in predictions:
    # 3. 确认这一块只含一个亚型，且所有亚型使用相同的变异和行序。
    cell = df["celltype"].iloc[0]
    if df["celltype"].nunique() != 1 or cell not in cells.index or cell in scores:
        raise ValueError(f"{cell} 的记录混入其他亚型、编号未知或重复出现")

    df = df.sort_values("index", ignore_index=True)
    if not np.array_equal(df["index"], expected_index):
        raise ValueError(f"{cell} 的变异行号有缺失或重复")

    current = df[["variant_id", "chr", "pos1", "ref", "alt"]]
    if variants is None:
        variants = current.copy()
    elif not current.equals(variants):
        raise ValueError(f"{cell} 的变异 ID、坐标或等位基因与首个亚型不一致")

    # 4. 读取这个亚型的 peak 预测。每个 peak 的五折 log count 取一次平均。
    peak_file = cells.at[cell, "peak_npz"]
    with np.load(peak_file) as peak:
        folds = peak["fold_ln"]
    assert folds.shape == (cells.at[cell, "n_peaks"], 5)
    background = np.sort(folds.mean(axis=1).astype(float))

    # 5. 三组都直接使用总表中的三个预测值。
    l2fc = df["l2fc"].to_numpy(dtype=float)
    ref_ln = df["count_ref_ln"].to_numpy(dtype=float)
    alt_ln = df["count_alt_ln"].to_numpy(dtype=float)
    assert np.isfinite(background).all() and np.isfinite(l2fc).all()
    assert np.max(np.abs((alt_ln - ref_ln) / np.log(2) - l2fc)) < 1e-5, cell

    # 6. 数出严格低于较强等位基因信号的 peak 个数，最低分位为 1/N。
    signal = np.maximum(ref_ln, alt_ln)
    lower = np.searchsorted(background, signal, side="left")
    aaq = np.maximum(1, lower) / len(background)
    score = np.abs(l2fc) * aaq
    scores[cell] = score

    # 保存最高分亚型的两个原始值。并列时取清单中靠前的亚型。
    col = cells.index.get_loc(cell)
    better = (score > best_score) | ((score == best_score) & (col < best_col))
    best_score[better] = score[better]
    best_col[better] = col
    best_l2fc[better] = l2fc[better]
    best_aaq[better] = aaq[better]
    if len(scores) % 20 == 0:
        print(name, len(scores), "个亚型已完成", flush=True)

# 7. 每个亚型的分数放一列，按公共清单排列全部 131 列。
if set(scores) != set(cells.index):
    raise ValueError("预测总表没有覆盖全部 131 个亚型")
ids = variants["variant_id"]
if name == "GWAS":
    # GWAS 总表里是原始标签，改用与预过滤名单一致的 chr:pos1:ref:alt。
    ids = variants["chr"] + ":" + variants["pos1"].astype(str) + ":" + variants["ref"] + ":" + variants["alt"]
assert ids.is_unique
matrix = pd.DataFrame(scores, columns=cells.index)
matrix.insert(0, "variant_id", ids)
path = out / "absL2FC_x_AAQ.tsv"
matrix.to_csv(path, sep="\t", index=False)
print(name, len(matrix), "个变异 ×", len(scores), "个亚型，已写入", path)

# 8. 单独保存参加 elbow 的变异名单。source_index 是全量矩阵中从 0 开始的行号。
if name == "GWAS":
    # 原项目已筛出常染色体 SNV，并排除了编码区和剪接位点重叠的变异。
    eligible_file = gwas_dir / "00_inputs/table/02_eligible.tsv"
    eligible = read_table(eligible_file, usecols=["source_index", "variant_id"])
else:
    # HAR 和 hCONDEL 通过输入检查后，预测总表中的全部变异都参加 elbow。
    eligible = pd.DataFrame({"source_index": expected_index, "variant_id": ids})

info = variants[["chr", "pos1", "ref", "alt"]].rename(columns={"pos1": "pos"})
info["dominant_l2fc"] = best_l2fc
info["dominant_AAQ"] = best_aaq
eligible = eligible.join(info, on="source_index")
eligible.to_csv(out / "elbow_input.tsv", sep="\t", index=False)
print(name, len(eligible), "个变异参加 elbow")
