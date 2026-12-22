# GWAS、HAR 和 hCONDEL 的 AAQ 加权分析

三组变异共用 131 个细胞亚型和同一套 peak 背景。每次运行处理一个数据集，独立计算 elbow、聚类和作图。运行前需要已有的 ChromBPNet 预测结果，GWAS 还需要上游预过滤名单。

| 脚本 | 主要输入 | 主要输出 |
|---|---|---|
| [01_matrix.py](01_matrix.py) | 当前数据集的一份预测总表、各亚型的 peak 预测，GWAS 另读预过滤名单 | 全量加权矩阵和带变异注释的 elbow 参与名单 |
| [02_elbow.py](02_elbow.py) | 01 的矩阵和名单 | 排名曲线、阈值、入选表 `selected.tsv` 和入选矩阵 |
| [03_umap_leiden.py](03_umap_leiden.py) | 02 的入选表和入选矩阵 | UMAP 坐标、Leiden 簇号、簇组成和四联图 |
| [04_heatmap.py](04_heatmap.py) | 02 的入选表和入选矩阵，HAR 另读 REF 频率表 | 热图、行列注释和按图排列的矩阵 |

**查看筛选后的变异信息，请打开本组的 `selected.tsv`。** 02 创建这张表，03 和 04 分别补上 UMAP、Leiden 和热图结果。每行对应一个入选变异，始终按 `source_index` 升序排列。

| 步骤 | `selected.tsv` 中的字段 | 含义 |
|---|---|---|
| 02 | `variant_id`、`source_index`、`chr`、`pos`、`ref`、`alt` | 变异 ID、全量矩阵行号、染色体、从 1 开始的位置、参考和替代等位基因 |
| 02 | `dominant_cell`、`major_class`、`dominant_l2fc`、`dominant_AAQ` | 最高分亚型、所属大类，以及该亚型带正负号的 L2FC 和 AAQ |
| 02 | `max_score`、`rank_all`、`rank_norm`、`score_norm`、`chord_distance`、`selected`、`gini` | 最高加权分、排名、归一化排名和分数、拐点计算距离、入选标记和 Gini |
| 03 | `UMAP1`、`UMAP2`、`leiden` | 二维坐标和 Leiden 簇号 |
| 04 | `variant_row`、`heatmap_group` | 热图从上到下的行号（从 1 开始）和分组（Universal 或 C1–C11） |
| 04，仅 HAR | `REF_FREQ` | 人群中参考等位基因的频率 |

## 在集群上运行

使用集群的 `pycisTopic` 环境和 CPU。把 `ds` 设为 `GWAS`、`HAR` 或 `hCONDEL`，注意大小写。若需复现已保存的 GWAS 坐标，请用第 03 节的命令替换下面的 03 命令。

```bash
cd /home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL
py=/home/oulin/.conda/envs/pycisTopic/bin/python
ds=HAR

"$py" -B 01_matrix.py "$ds"
"$py" -B 02_elbow.py "$ds"
"$py" -B 03_umap_leiden.py "$ds"
"$py" -B 04_heatmap.py "$ds"
```

先运行 01 和 02。若已有的 `elbow_input.tsv` 只有行号和 ID，请从 01 开始重跑，以生成六列注释。

03 和 04 的计算彼此独立，只画热图时可以跳过 03。两步都会更新同一份 `selected.tsv`，同一数据集请先后执行。重跑 03 或 04 会更新本步的字段，保留另一步的结果。重跑 02 会重建 `selected.tsv`，需要重新执行 03 和 04 才能补齐绘图结果。

## common.py 与公共输入

四个脚本都会自动导入 [common.py](common.py)，无需单独运行。它检查数据集名称，用 `Path(__file__).resolve().parent` 找到代码目录 `folder`。`inputs` 指向该目录下的 `inputs/`，`out` 指向 `results/<数据集>/`，运行时自动创建结果目录。

四个脚本都读取同一份 [peak_reference.tsv](inputs/peak_reference.tsv)。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/inputs/peak_reference.tsv
```

- `celltype` 是亚型编号，清单中的行序决定矩阵的 131 列顺序。`subtype` 为亚型名称，`major`、`major_name`、`color` 为 C1–C11 的大类编号、名称和颜色。
- `peak_npz` 是各亚型五折 peak 预测的完整路径。01 按 `n_peaks` 核对峰数。更换 peak 文件或注释时需同步更新清单。
- `read_table()` 按制表符读表，使用 `float_precision="round_trip"` 读取浮点数。`read_selected()` 核对变异 ID 的行序和亚型列序，只将 02 的字段和入选矩阵交给绘图脚本。
- `update_selected()` 按 `variant_id` 将本步的绘图结果写回 `selected.tsv`。热图重新排列变异后，每个变异仍能对应到原来那一行。
- `common.py` 将 Numba、OpenMP、OpenBLAS 和 MKL 的线程数设为 1，使用 Matplotlib 的 Agg 后端绘图。`.matplotlib/` 和 `.numba/` 是各组结果目录下的缓存目录。

完整运行后，每组有 11 份 TSV 和 3 份 PDF。下文的输出文件名均相对于本组结果目录。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/GWAS/
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/HAR/
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/hCONDEL/
```

## 01　从预测总表计算 |L2FC| × AAQ 矩阵

### 输入文件

每个数据集只读取下面对应的一份 CSV。每行代表一个变异在一个亚型中的预测。GWAS 总表位于原项目，HAR 和 hCONDEL 的分批预测已分别合并到 `inputs/` 下。若更新预测，需先更新对应的合并表。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/New_version_261207/all_celltype_Variants/all_celltypes.variant_effects.long.merged.csv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/inputs/HAR.variant_effects.long.merged.csv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/inputs/hCONDEL.variant_effects.long.merged.csv
```

各亚型的 peak 预测文件由公共清单的 `peak_npz` 列指定。下方第一行给出文件名格式，第二行是 C1.18 的实际路径。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/New_version_261207/01_aaq_elbow/data/peak5/peaks/{celltype}.npz
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/New_version_261207/01_aaq_elbow/data/peak5/peaks/C1.18.npz
```

**GWAS 额外读取以下合格名单。** 上游已保留常染色体上的单碱基替换，并排除与编码区或剪接位点重叠的变异。01 保留全量矩阵，另存名单。到 02 才按名单取行。HAR 和 hCONDEL 的总表中全部变异都参加 elbow。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/New_version_261207/00_inputs/table/02_eligible.tsv
```

| 数据集 | 每个亚型的变异数 `n_variants` | 01 全量矩阵（变异 × 亚型） | 参加 02 排名的变异数 |
|---|---:|---:|---:|
| GWAS | 496,197 | 496,197 × 131 | 460,317 |
| HAR | 16,326 | 16,326 × 131 | 16,326 |
| hCONDEL | 10,032 | 10,032 × 131 | 10,032 |

<details>
<summary>追溯合格名单和合并总表的来源（运行 01 时无需读取下列文件）</summary>

GWAS 上游预过滤脚本生成 `02_eligible.tsv`。HAR 和 hCONDEL 的 `prefilter.tsv` 记录各批次的输入检查。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/New_version_261207/00_inputs/scripts/01_02_prefilter.py
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/AAQ_peak5_HAR_hCONDEL_261217/HAR/table/prefilter.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/AAQ_peak5_HAR_hCONDEL_261217/hCONDEL/table/prefilter.tsv
```

HAR 和 hCONDEL 各自按 `input_files.tsv` 中的批次顺序纵向拼接两份预测表，表头只保留一次。下面每组三行依次为批次清单和两份原始预测表。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/AAQ_peak5_HAR_hCONDEL_261217/HAR/table/input_files.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/New_version_HAR_261217/all_celltype_HAR_Variants_new1/all_celltypes.variant_effects.long.csv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/New_version_HAR_261217/all_celltype_HAR_Variants_new2/all_celltypes.variant_effects.long.csv

/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/AAQ_peak5_HAR_hCONDEL_261217/hCONDEL/table/input_files.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/all_celltype_hCONDEL_Variants_2/11_celltypes.variant_effects.long.csv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/all_celltype_hCONDEL_Variants_2/all_celltypes.variant_effects.long.csv
```

</details>

### 计算过程

1. **选择总表。** 根据数据集确定 `prediction_file` 和 `n_variants`。同一亚型的记录必须连续，各亚型的变异数必须相同。更换总表时要同步核对路径、每个亚型的行数和排列方式。
2. **按亚型读取。** `pd.read_csv` 只读所需的 10 列，用 `chunksize=n_variants` 每次读一个亚型。
3. **对齐变异。** 检查每块只含一个已知且未重复的亚型。按 `index` 排序，核对行号从 0 到 `n_variants − 1`。每块的 `variant_id`、`chr`、`pos1`、`ref`、`alt` 必须与第一块逐行一致。
4. **计算 peak 背景。** 读取该亚型的 `fold_ln`，形状为 N × 5。对每个 peak 的五折预测 log count 取均值，再将 N 个均值升序排列。每个 peak 只计一次。
5. **读取变异预测值。** 直接使用总表中的 `l2fc`、`count_ref_ln`、`count_alt_ln`。用 `(count_alt_ln − count_ref_ln) / ln(2)` 核对带方向的 `l2fc`，绝对误差须小于 `1e-5`。
6. **计算每个格子的分数。** 取两种等位基因中较大的 log count 作为信号，统计背景均值严格低于该信号的 peak 数 k。相等的 peak 不计入。分位数下限为 `1/N`。

   ```text
   signal = max(count_ref_ln, count_alt_ln)
   AAQ    = max(1, k) / N
   X      = |l2fc| × AAQ
   ```

   例如 GWAS 的 `chr1:823069:G:A` 在 C1.18 的信号为 `max(2.501877, 2.518429) = 2.518429`。74,332 个 peak 中有 2 个低于它，因此 `X = |0.02388| × 2 / 74332 ≈ 0.000000642523`。

   每读完一个亚型，就把该列分数与每个变异此前的最高分比较。出现更高分时，同时记录该亚型的原始 `l2fc` 和 `AAQ`。最高分并列时取 `peak_reference.tsv` 中靠前的亚型，与总表的读取顺序无关。

7. **组装全量矩阵。** 确认 131 个亚型齐全，按公共清单排列分数列。GWAS 用 `chr:pos1:ref:alt` 重建 ID，HAR 和 hCONDEL 使用总表的 `variant_id`。检查 ID 唯一。
8. **生成参与名单。** GWAS 从 `02_eligible.tsv` 提取 `source_index` 和 `variant_id`。HAR 和 hCONDEL 使用全量矩阵中所有变异的行号和 ID。三组均按 `source_index` 补入六列注释。`pos` 直接取预测总表的 `pos1`，`ref` 和 `alt` 保留原始等位基因序列。

### 输出文件

| 文件 | 内容 |
|---|---|
| `absL2FC_x_AAQ.tsv` | 首列为 `variant_id`，其余 131 列为加权分数 X。若需效应方向，可回查总表的 `l2fc` |
| `elbow_input.tsv` | 每个参与排名的变异一行，含 `source_index`、`variant_id`、`chr`、`pos`、`ref`、`alt`、`dominant_l2fc` 和 `dominant_AAQ`。`source_index` 从 0 开始，不计表头 |

## 02　计算 elbow、筛选变异并计算 Gini

### 输入文件

除公共亚型清单外，02 读取 01 输出的两个文件。下方每两行对应一个数据集。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/GWAS/absL2FC_x_AAQ.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/GWAS/elbow_input.tsv

/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/HAR/absL2FC_x_AAQ.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/HAR/elbow_input.tsv

/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/hCONDEL/absL2FC_x_AAQ.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/hCONDEL/elbow_input.tsv
```

先检查矩阵的变异 ID 唯一、亚型列与清单一致。参与名单的 `source_index` 必须是非负整数，严格递增，允许跳号。按 `matrix.iloc[source_index]` 取行，逐行核对 `variant_id`。三组从这里开始使用相同的筛选方法。

### 计算过程

1. **计算最高分与排名。** 每行取 131 个分数中的最大值 `max_score`。对应亚型记作 `dominant_cell`，所属大类记作 `major_class`。同一行多个亚型并列最高时取清单中靠前的亚型。变异按最高分降序排列，同分保留原始行序。
2. **计算到首尾连线的距离。** 设参与变异数为 m，名次 r 从 1 开始，降序分数为 s₁ 到 sₘ。将名次和原始分数分别线性缩放到 [0, 1]。归一化后的首尾连线为 `x + y = 1`。

   ```text
   x = (r − 1) / (m − 1)
   y = (sᵣ − sₘ) / (s₁ − sₘ)
   d = |1 − x − y| / √2
   ```

3. **取拐点并筛选。** 取距离 d 第一次达到最大值的名次，将该点的原始分数作为 `cutoff`。保留所有 `max_score ≥ cutoff` 的变异。边界同分时入选数可以大于拐点名次。判断使用原精度阈值，图标题仅显示 8 位小数。
4. **计算 Gini。** 对每个参加排名的变异，将 n = 131 个分数从小到大排为 x₁ 到 xₙ，计算下式的分子和分母。仅对入选行做除法，将结果写入 `selected.tsv`。Gini 越高，分数越集中在少数亚型。Gini 用于注释和热图分组，不参与 elbow 筛选。

   ```text
   Gini = Σ[(2i − n − 1) × xᵢ] / (n × Σxᵢ)     i = 1, …, n
   ```

   02 按 `source_index` 和 `variant_id` 将入选变异的注释与排名表一一对应，核对 `|dominant_l2fc| × dominant_AAQ = max_score`。这两个值来自同一个最高分亚型。

### 输出文件

| 文件 | 内容与顺序 |
|---|---|
| `rank_curve.tsv` | 按 `rank_all` 从 1 开始排列全部参与变异。含原始行号、ID、最高分及对应亚型和大类、`rank_norm`、`score_norm`、`chord_distance` 和 `selected`（1 入选，0 未入选） |
| `elbow.tsv` | 一行汇总 `dataset`、`n_tested`、`elbow_rank`、`cutoff` 和 `n_selected` |
| `elbow.pdf` | 左图为原始分数随名次变化的曲线，右图为到首尾连线的距离，圆点标出拐点 |
| `selected.tsv` | 按 `source_index` 升序保存入选变异的六列注释、排名表字段和 `gini`。03、04 完成后在此表补充绘图结果 |
| `selected_matrix.tsv` | 与 `selected.tsv` 逐行对应，保留 01 中入选变异的全部 131 列分数 |

## 03 和 04 的共同输入

两个脚本都用 `read_selected()` 读取 02 的入选表和入选矩阵。下方每两行对应一个数据集。04 处理 HAR 时另读一份频率表。

```text
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/GWAS/selected.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/GWAS/selected_matrix.tsv

/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/HAR/selected.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/HAR/selected_matrix.tsv

/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/hCONDEL/selected.tsv
/home/oulin/chrombpnet/chrombpnet_use_snakefile/AAQ_GWAS_HAR_hCONDEL/results/hCONDEL/selected_matrix.tsv
```

## 03　UMAP 降维与 Leiden 聚类

### 计算过程

1. **拟合 UMAP。** `selected_matrix.tsv` 中的每行代表一个变异，131 列是特征。所有入选变异都参与计算，包括热图中归为 Universal 的变异。将矩阵转为连续存储的 `float32`，保留原始分数尺度。使用余弦距离、`n_neighbors=30`、`min_dist=0.1`、`n_components=2`、谱初始化、`random_state=42` 和 `n_jobs=1`。
2. **在高维近邻图上做 Leiden。** 从 `model.graph_` 取严格上三角，每条无向边只取一次，保留边权。Leiden 使用 `modularity`、`resolution=1.0`、`n_iterations=2`，随机种子为 42。二维坐标只用于展示。
3. **给簇编号。** 按簇内变异数降序，从 1 开始编号。簇大小相同时，按各簇在入选表中首次出现的顺序编号。变异的行序和簇成员保持不变。三组独立聚类，簇号不能跨数据集直接对应。
4. **绘制四联图。** 四幅图共用同一套坐标。后面三幅沿用原项目的散点叠放顺序。颜色只影响显示，表中保留原值。

   | 位置 | 着色依据 | 配色和范围 |
   |---|---|---|
   | 左上 | 最高分大类 | 使用亚型清单中的 C1–C11 颜色，Universal 变异保留其最高分大类 |
   | 右上 | Leiden 簇 | 每个簇号对应原项目的一种固定颜色 |
   | 左下 | 最高加权分 | 黄、橙、红，取 `YlOrRd` 色带的 19%–99.4% 区间。按 0.25–1 线性着色，超出范围的值使用对应端点的颜色 |
   | 右下 | Gini | `RdYlBu_r`，从低到高为蓝、黄、红，范围 0–1 |

即使固定了随机种子，CPU 编译环境也可能影响二维坐标。本目录中的 GWAS 图沿用原项目的 Numba 编译设置。重跑 GWAS 时，在上面的运行命令中将 03 换为以下命令。HAR 和 hCONDEL 使用普通命令。

```bash
NUMBA_CPU_NAME=cascadelake NUMBA_CPU_FEATURES='' "$py" -B 03_umap_leiden.py GWAS
```

### 输出文件

| 文件 | 内容 |
|---|---|
| `variants.tsv` | 02 的入选字段及 `UMAP1`、`UMAP2` 和 `leiden`。这三列也写回 `selected.tsv` |
| `leiden_by_class.tsv` | 每行对应一个 Leiden 簇，每列对应一个大类（C1–C11），每格记录变异数 |
| `umap_leiden.pdf` | 按最高分大类、Leiden 簇、最高分和 Gini 着色的四联图 |

## 04　按细胞大类做双向层次聚类并绘制热图

### 输入文件

使用上方 02 输出的 `selected.tsv` 和 `selected_matrix.tsv`。**仅 HAR** 额外读取下方的人群 REF 频率表。

```text
/home/sunkeyong/Multispecies_analysis/HAR_and_HAQERs/HAR_Variants_Calling/hg38_vs_panTro6/minMatch/0.99/HAR.SNV.hg38.withfrq.tsv
```

### 计算过程

1. **将 Universal 行置顶。** `gini < 0.4` 的变异归为 Universal，按 Gini 升序排列，同分按 `source_index` 升序排列。它们不参与行树和列树的构建。`gini ≥ 0.4` 的变异按最高分大类分组。
2. **在各大类内聚类。** 依次处理 C1–C11。取本类变异和本类亚型组成子矩阵 B，分别对 B 和 Bᵀ 的行使用欧氏距离和平均连接法做层次聚类。`leaves_list` 给出行序和列序。某一轴只有一个对象时，只跳过该轴的聚类。例如 C5 只有一个亚型，仍可对多个变异做行聚类。某类没有变异时，保留该类原始列序。
3. **重排完整矩阵。** 先排 Universal，再拼接各类行序。列按 C1–C11 的类内叶序拼接。移动整行和整列，保留所有跨类分数。HAR 用 `chr`、`pos`、`ref`、`alt` 与人群频率表的 `#CHROM`、`POS`、`REF`、`ALT` 一一匹配，检查 `REF_FREQ` 在 [0, 1] 内。频率仅作注释。
4. **画图。** 黑框标出行列同属一个大类的区域。右侧显示 Gini 和最高分 Max，HAR 另有 REF AF 分段色条，频率恰好为 1 的位点单独着色。主图、Gini 和 Max 色标范围为 0–1，输出矩阵保留原始数值。

   PDF 中的热图每个亚型占 100 个同色像素，131 列共 13,100 像素宽。每行按图的实际高度分配整数个像素，至少保留 1 个像素。主图和右侧注释条共用同一行高，关闭插值和重采样。聚类树、分组边框和文字保留为矢量图形。

### 输出文件

| 文件 | 内容 |
|---|---|
| `heatmap.pdf` | 热图、行列树、大类标注、变异数量和右侧注释色条 |
| `heatmap_rows.tsv` | 按图从上到下排列，含 02 的入选字段及 `variant_row`、`heatmap_group`。HAR 另含 `REF_FREQ`。新增字段也写回 `selected.tsv` |
| `heatmap_columns.tsv` | 按图从左到右排列，含 `cell_column`、`celltype`、`subtype`、`major`、`major_name` 和 `color` |
| `heatmap_matrix.tsv` | 与图同序的分数矩阵。首列为 `variant_id`，其余列以 `celltype` 命名 |

## 如何查结果

- **查某个变异是否入选**　按 `variant_id` 查询 `rank_curve.tsv` 的 `max_score` 和 `selected`。GWAS 未通过预过滤的变异只在全量矩阵中，排名表中没有这些行。
- **查热图中的格子**　用 `heatmap_rows.tsv` 和 `heatmap_columns.tsv` 中的行列编号找到 `variant_id` 和 `celltype`，再到 `heatmap_matrix.tsv` 查值。`variant_row`、`cell_column` 和 `rank_all` 从 1 开始，`source_index` 从 0 开始。
- **关联 UMAP 和热图**　完整运行后，直接查看 `selected.tsv` 同一行的 `UMAP1`、`UMAP2`、`leiden`、`variant_row` 和 `heatmap_group`。Universal 变异仍有自己的 `major_class` 和 `leiden`。
