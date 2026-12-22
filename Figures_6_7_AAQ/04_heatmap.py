"""按 Gini 和最高分大类分组，类内双向层次聚类，按叶序画完整矩阵。"""
from common import name, out, cells, groups, read_selected, read_table, update_selected
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, Normalize
from matplotlib.patches import Rectangle


def cluster(block, indices):
    # 当前轴不足两个对象，或另一轴为空时，保留当前轴的顺序。
    if len(indices) < 2 or block.shape[1] == 0:
        return indices, None
    tree = linkage(block, method="average", metric="euclidean")
    return indices[leaves_list(tree)], tree


def draw_grid(ax, values, cmap, norm):
    # 每列用 100 个同色像素。每行至少占一个像素，主图和注释条共用相同的行高。
    n_rows, n_cols = values.shape
    height = ax.get_position().height * ax.figure.get_figheight()
    row_pixels = int(np.ceil(600 * height / n_rows))
    scale = plt.cm.ScalarMappable(norm, cmap)
    rgba = scale.to_rgba(values, bytes=True)
    ax.set(xlim=(0, n_cols), ylim=(n_rows, 0))
    # 每次导出最多 8 列，避免大图自动生成调色板时合并浅色。
    for left in range(0, n_cols, 8):
        right = min(left + 8, n_cols)
        pixels = np.repeat(rgba[:, left:right], row_pixels, axis=0).repeat(100, axis=1)
        ax.imshow(pixels, extent=(left, right, n_rows, 0), origin="upper",
                  aspect="auto", interpolation="none", resample=False)
    ax.set_axis_off()
    return scale


# 1. Universal 放最上方，按 Gini 升序排列，不进入任何一棵树。
rows, X = read_selected()
rows["heatmap_group"] = np.where(rows.gini < 0.4, "Universal", rows.major_class)
universal = rows[rows.heatmap_group == "Universal"].sort_values(["gini", "source_index"])
row_order = universal.index.tolist()
col_order = []
blocks = []

# 2. 每个大类取“本类变异 × 本类亚型”子矩阵，分别聚类行和列。
for group in groups:
    r = np.flatnonzero(rows.heatmap_group == group)
    c = np.flatnonzero(cells.major == group)
    block = X[np.ix_(r, c)]
    r, row_tree = cluster(block, r)
    c, col_tree = cluster(block.T, c)
    blocks.append((group, len(row_order), len(col_order), len(r), len(c), row_tree, col_tree))
    row_order.extend(r)
    col_order.extend(c)

# 3. 移动整行、整列，保留跨类分数。表格顺序与图完全一致。
M = X[np.ix_(row_order, col_order)]
rows = rows.iloc[row_order].copy()
cols = cells.iloc[col_order][["subtype", "major", "major_name", "color"]].reset_index()
rows.insert(0, "variant_row", np.arange(1, len(rows) + 1))
cols.insert(0, "cell_column", np.arange(1, len(cols) + 1))

# HAR 额外标记人群 REF 频率。用染色体、1 起始位置、REF 和 ALT 匹配。
if name == "HAR":
    freq = read_table("/home/sunkeyong/Multispecies_analysis/HAR_and_HAQERs/"
                      "HAR_Variants_Calling/hg38_vs_panTro6/minMatch/0.99/HAR.SNV.hg38.withfrq.tsv")
    freq = freq.rename(columns={"#CHROM": "chr", "POS": "pos", "REF": "ref", "ALT": "alt"})
    keys = ["chr", "pos", "ref", "alt"]
    rows = rows.merge(freq[keys + ["REF_FREQ"]], on=keys, how="left", validate="one_to_one")
    rows["REF_FREQ"] = rows.REF_FREQ.astype(float)
    assert rows.REF_FREQ.between(0, 1).all()

rows.to_csv(out / "heatmap_rows.tsv", sep="\t", index=False)
cols.to_csv(out / "heatmap_columns.tsv", sep="\t", index=False)
matrix = pd.DataFrame(M, index=rows.variant_id, columns=cols.celltype)
matrix.to_csv(out / "heatmap_matrix.tsv", sep="\t")
print(name, M.shape, "Universal", len(universal))

# 4. 只在着色时将显示范围限制在 0–1。PDF 中保留原矩阵的全部像素。
fig = plt.figure(figsize=(14.5, 14))
fig.suptitle(f"{name}   ·   {len(rows):,} variants × {len(cols)} cell subtypes", fontsize=16, y=.975)
n, p = M.shape
bottom, height = .125, .75
# 每列占 5 个 PDF 点，使各块的边界落在同一网格上。
width = p * 5 / (fig.get_figwidth() * 72)
ax = fig.add_axes([.25, bottom, width, height])
unit = Normalize(0, 1, clip=True)
image = draw_grid(ax, M, "YlOrRd", unit)
ax.vlines(np.arange(1, p), 0, n, colors="white", linewidth=.07, alpha=.45, zorder=.5)
ax.text(-.11, len(universal)/2, f"Universal   {len(universal):,}", ha="right", va="center",
        transform=ax.get_yaxis_transform(), fontsize=9)

# 树和黑框均按各组实际行列数定位。
for group, y, x, h, w, row_tree, col_tree in blocks:
    info = cols.iloc[x]
    ax.text(-.11, y+h/2, f"{group}  {info.major_name}   {h:,}", ha="right", va="center",
            transform=ax.get_yaxis_transform(), fontsize=9)
    ax.text(x+w/2, 1.008, group, transform=ax.get_xaxis_transform(), ha="center", fontsize=8)
    ax.add_patch(Rectangle((x, 0), w, -n*.005, color=info.color, lw=0, clip_on=False))
    ax.add_patch(Rectangle((x, y), w, h, fill=False, ec="#253342", lw=.8))
    if row_tree is not None:
        left = ax.inset_axes([-.1, 1-(y+h)/n, .095, h/n])
        dendrogram(row_tree, ax=left, orientation="left", no_labels=True,
                   color_threshold=0, above_threshold_color="#394757")
        left.invert_yaxis()
        left.set_axis_off()
    if col_tree is not None:
        top = ax.inset_axes([x/p, 1.025, w/p, .05])
        dendrogram(col_tree, ax=top, no_labels=True, color_threshold=0, above_threshold_color="#394757")
        top.set_axis_off()

# 右边的行注释与热图共享行序，底部显示各自的色标。
legends = [("|L2FC| × AAQ", image)]
tracks = [("Gini", rows.gini, "Purples", unit), ("Max", rows.max_score, "Blues", unit)]
if name == "HAR":
    # 最后一段单独标记 REF_FREQ 恰好为 1 的位点。
    edges = [0, .5, .9, .99, .999, .9999, 1, np.nextafter(1., 2.)]
    tracks.append(("REF AF", rows.REF_FREQ, "Greens", BoundaryNorm(edges, 256)))
for i, (title, values, cmap, norm) in enumerate(tracks):
    side = fig.add_axes([.89 + .038*i, bottom, .016, height])
    strip = draw_grid(side, values.to_numpy()[:, None], cmap, norm)
    side.set_title(title, fontsize=8)
    legends.append((title, strip))

for i, (title, artist) in enumerate(legends):
    bar = fig.add_axes([.20 + .2*i, .04, .15, .01])
    ticks = [0, .9, .999, 1] if title == "REF AF" else [0, .5, 1]
    cb = fig.colorbar(artist, cax=bar, orientation="horizontal", ticks=ticks)
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor("face")
    bar.tick_params(labelsize=8)
    bar.set_title(title, fontsize=10)
fig.savefig(out / "heatmap.pdf")
update_selected(rows)
