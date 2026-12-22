"""用入选变异的 131 维分数拟合 UMAP，在加权近邻图上做 Leiden。"""
from common import name, out, cells, groups, read_selected, update_selected
import random
import igraph as ig
import numpy as np
import pandas as pd
import umap
from scipy.sparse import triu
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, hsv_to_rgb, to_hex

# 1. 用入选变异的 131 列原始分数拟合 UMAP。
rows, X = read_selected()
model = umap.UMAP(n_neighbors=30, min_dist=0.1, n_components=2, metric="cosine",
                  init="spectral", random_state=42, n_jobs=1)
model.fit(np.ascontiguousarray(X, dtype=np.float32))
rows[["UMAP1", "UMAP2"]] = model.embedding_.astype(float)

# 2. 在高维近邻图上做 Leiden，每条无向边只取一次。
edges = triu(model.graph_, k=1, format="coo")
graph = ig.Graph(n=len(rows), edges=list(zip(edges.row.tolist(), edges.col.tolist())))
ig.set_random_number_generator(random.Random(42))
clusters = graph.community_leiden(weights=edges.data.astype(float).tolist(),
                                  objective_function="modularity", resolution=1.0, n_iterations=2)

# 3. 按簇大小降序编号。大小相同的簇按首次出现的顺序排列。
labels = pd.Series(clusters.membership)
cluster_size = labels.value_counts(sort=False)
cluster_size = cluster_size.sort_values(ascending=False, kind="stable")

# 最大簇编号为 1。只替换编号，保留每个变异在表中的位置。
new_id = {}
for i, old_id in enumerate(cluster_size.index, start=1):
    new_id[old_id] = i

rows["leiden"] = labels.map(new_id)
n_clusters = len(cluster_size)
rows.to_csv(out / "variants.tsv", sep="\t", index=False)
counts = pd.crosstab(rows.leiden, rows.major_class).reindex(columns=groups, fill_value=0)
counts.to_csv(out / "leiden_by_class.tsv", sep="\t")
print(name, len(rows), "个变异，", n_clusters, "个 Leiden 簇")

# 4. 四幅图共用同一套坐标。Universal 在这里保留最高分大类。
fig, axes = plt.subplots(2, 2, figsize=(11, 9), constrained_layout=True)
fig.suptitle(f"{name}   ·   {len(rows):,} variants", fontsize=15)
size = 2 if len(rows) > 2000 else 10
points = dict(s=size, linewidths=0)
for group in groups:
    part = rows[rows.major_class == group]
    info = cells[cells.major == group].iloc[0]
    axes[0, 0].scatter(part.UMAP1, part.UMAP2, color=info.color,
                       label=f"{group}  {info.major_name}", **points)
axes[0, 0].legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False,
                  fontsize=8, markerscale=5 / np.sqrt(size), handletextpad=0.2)
axes[0, 0].set_title("Highest-scoring cell class")

# 后三幅图沿用原图的点叠放顺序，不改变输出表的行序。
order = np.argsort(pd.util.hash_array(rows.source_index.to_numpy(dtype=np.uint64)), kind="stable")
plot = rows.iloc[order]

# 每个 Leiden 簇按原项目的簇号取固定颜色。
palette = {}
for i in range(n_clusters):
    hue = (i * .618034 + .57) % 1
    saturation = .76 if i % 2 == 0 else .60
    value = [.74, .90, .57][i % 3]
    palette[i + 1] = to_hex(hsv_to_rgb([hue, saturation, value]))

ax = axes[0, 1]
ax.scatter(plot.UMAP1, plot.UMAP2, c=plot.leiden.map(palette), **points)
for k, part in rows.groupby("leiden"):
    ax.text(part.UMAP1.median(), part.UMAP2.median(), str(k), ha="center", va="center",
            fontsize=8, bbox=dict(facecolor="white", edgecolor="none", alpha=.8, pad=1))
ax.set_title(f"Leiden  ·  {n_clusters} clusters")

# 最高分使用原图的黄橙红色阶，Gini 从蓝色过渡到黄色、红色。
colors = plt.get_cmap("YlOrRd")(np.linspace(.19, .994, 256))
score_cmap = LinearSegmentedColormap.from_list("magnitude", colors)
for ax, data, title, cmap, ticks in [
    (axes[1, 0], plot.max_score, "Max |L2FC| × AAQ", score_cmap, np.linspace(.25, 1, 6)),
    (axes[1, 1], plot.gini, "Gini", "RdYlBu_r", np.linspace(0, 1, 5)),
]:
    norm = Normalize(ticks[0], 1, clip=True)
    ax.scatter(plot.UMAP1, plot.UMAP2, c=data, cmap=cmap, norm=norm, alpha=.97, **points)
    bar = fig.colorbar(plt.cm.ScalarMappable(norm, cmap), ax=ax, ticks=ticks, shrink=.7)
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor("face")
    if data.name == "max_score":
        bar.set_ticklabels([f"{t:.2f}" for t in ticks[:-1]] + ["≥1.00"])
    ax.set_title(title)
for ax in axes.flat:
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
    ax.spines[["top", "right"]].set_visible(False)
fig.savefig(out / "umap_leiden.pdf", dpi=300)
update_selected(rows)
