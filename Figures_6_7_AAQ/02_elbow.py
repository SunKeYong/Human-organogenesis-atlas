"""各组独立计算 elbow，保存排序过程、入选矩阵和 Gini。"""
from common import name, out, cells, read_table
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# 三组都读取 01 的全量矩阵和参与名单，按原始行号取行，再逐一核对 ID。
matrix = read_table(out / "absL2FC_x_AAQ.tsv", index_col="variant_id")
eligible = read_table(out / "elbow_input.tsv")
assert matrix.index.is_unique and matrix.columns.equals(cells.index)
source_index = eligible.source_index.to_numpy()
assert np.issubdtype(source_index.dtype, np.integer)
assert (source_index >= 0).all() and (np.diff(source_index) > 0).all()
matrix = matrix.iloc[source_index]
np.testing.assert_array_equal(matrix.index, eligible.variant_id)

# 1. 每个变异取同一行的最高分，稳定降序排列。
X = np.ascontiguousarray(matrix.to_numpy(dtype=float))
assert np.isfinite(X).all() and X.min() >= 0
score = X.max(axis=1)
order = np.argsort(-score, kind="stable")
y = score[order]
assert y[0] > y[-1]

# 2. 排名和原始分数分别缩放到 [0,1]。首尾连线为 x + y = 1。
rank = np.arange(1, len(y) + 1)
x_norm = (rank - 1) / (len(y) - 1)
y_norm = (y - y[-1]) / (y[0] - y[-1])
distance = np.abs(1 - x_norm - y_norm) / np.sqrt(2)

# 3. 取第一个最远点。用原精度阈值筛选，边界同分全部保留。
i = distance.argmax()
cutoff = y[i]
keep = score >= cutoff
# 按排名取出每个变异最高分所在的列，并列时取清单中靠前的亚型。
best_col = X.argmax(axis=1)[order]
curve = pd.DataFrame({
    "variant_id": matrix.index[order], "source_index": source_index[order],
    "dominant_cell": cells.index[best_col], "major_class": cells.major.to_numpy()[best_col],
    "rank_all": rank, "max_score": y, "rank_norm": x_norm, "score_norm": y_norm,
    "chord_distance": distance, "selected": keep[order].astype(int)
})
curve.to_csv(out / "rank_curve.tsv", sep="\t", index=False)
summary = dict(dataset=name, n_tested=len(y), elbow_rank=i+1, cutoff=cutoff, n_selected=keep.sum())
pd.DataFrame([summary]).to_csv(out / "elbow.tsv", sep="\t", index=False)
print(summary)

# 4. 按原行序整理入选变异，在全部参与行上算 Gini 的分子和分母。
selected = eligible.loc[keep].merge(curve, on=["source_index", "variant_id"], validate="one_to_one")
np.testing.assert_array_equal(selected.variant_id, matrix.index[keep])
np.testing.assert_array_equal(selected.dominant_l2fc.abs() * selected.dominant_AAQ, selected.max_score)
n = X.shape[1]
weights = 2 * np.arange(1, n + 1) - n - 1
numerator = np.sort(X, axis=1) @ weights
denominator = n * X.sum(axis=1)
selected["gini"] = numerator[keep] / denominator[keep]
selected.to_csv(out / "selected.tsv", sep="\t", index=False)
matrix.loc[keep].to_csv(out / "selected_matrix.tsv", sep="\t")

# 左图看原始曲线，右图看用于定阈值的距离。
fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), constrained_layout=True)
fig.suptitle(f"{name}   |   rank {i+1:,}   ·   cutoff {cutoff:.8f}   ·   kept {keep.sum():,}")
for ax, values, label in zip(axes, (y, distance), ("Max |L2FC| × AAQ", "Distance to chord")):
    ax.plot(rank, values, color="#34495e", lw=1.4)
    ax.plot(rank[:i+1], values[:i+1], color="#09816d", lw=1.7)
    ax.axvline(i+1, ls="--", color="#84929e", lw=0.9)
    ax.scatter(i+1, values[i], color="#bc4822", s=27, zorder=3)
    ax.set(xlabel="Rank", ylabel=label)
    ax.spines[["top", "right"]].set_visible(False)
fig.savefig(out / "elbow.pdf")
