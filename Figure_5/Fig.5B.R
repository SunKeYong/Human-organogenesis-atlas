# ============================================================
# Accessibility heatmap of Apes_specific peaks
# ============================================================


# 1. 加载需要的包
# ------------------------------------------------------------

Sys.umask("022")

library(data.table)
library(ComplexHeatmap)
library(circlize)
library(grid)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list2")


# 2. 读取 peak 注释信息
# ------------------------------------------------------------

peak_meta <- fread(
  "../Files/HE_Peak_anno_meta.csv",
  select = c("chr",
             "start",
             "end",
             "Fig4B_Evolution clade",
             "TE_overlap",
             "phastCons100way",
             "CRE_Mappability_50bp",
             "Gini_score"),
  data.table = FALSE
)

colnames(peak_meta)[4] <- "clade"


# 构建 peak ID

peak_meta$Peaks <- paste0(
  peak_meta$chr, ":",
  peak_meta$start, "-",
  peak_meta$end
)

head(peak_meta)

dim(peak_meta)

table(peak_meta$clade)


# 3. 提取 Apes_specific peaks
# ------------------------------------------------------------

apes <- subset(
  peak_meta,
  clade == "Apes_specific"
)

apes_id <- apes$Peaks

length(apes_id)

head(apes_id)

# 12053 peaks


# 4. 读取不同细胞类型的原始 peak count matrix
# ------------------------------------------------------------

peak_mat <- fread(
  "../Files/HE_peak_by_celltype_raw_matrix.tsv",
  sep = "\t",
  header = TRUE,
  data.table = FALSE
)

dim(peak_mat)

peak_mat[1:5, 1:10]


# 构建 peak ID

count_id <- paste0(
  peak_mat$chr, ":",
  peak_mat$start, "-",
  peak_mat$end
)


# 提取131个细胞亚型的列名

subtype <- grep(
  "^C[0-9]+\\.[0-9]+$",
  colnames(peak_mat),
  value = TRUE
)

length(subtype)

head(subtype)


# 5. 设置细胞大类的排列顺序和颜色
# ------------------------------------------------------------

major_order <- c(
  "C10", "C3", "C11", "C6", "C7", "C5",
  "C2", "C4", "C9", "C8", "C1"
)

major_colors <- c(
  C1  = "#FDCDA1",
  C2  = "#FF99C9",
  C3  = "#9970A1",
  C4  = "#9999F9",
  C5  = "#F1A039",
  C6  = "#59B9D2",
  C7  = "#2A6364",
  C8  = "#F0DFF9",
  C9  = "#EB5A5F",
  C10 = "#76EEB0",
  C11 = "#56BC74"
)


# 提取大类名称

major <- sub("\\..*$", "", subtype)


# 提取亚型编号

subtype_num <- as.integer(
  sub("^.*\\.", "", subtype)
)


# 按照大类及亚型编号进行排序

col_order <- order(
  match(major, major_order),
  subtype_num
)

subtype <- subtype[col_order]

major <- major[col_order]

subtype

table(major)


# 6. 计算每个细胞亚型的 library size
# ------------------------------------------------------------

# 使用全部 peaks 的原始计数计算 library size

libsize <- colSums(peak_mat[, subtype, drop = FALSE])

head(libsize)

stopifnot(all(libsize > 0))


# 7. 提取 Apes_specific peaks 的 count matrix
# ------------------------------------------------------------

idx <- match(apes_id, count_id)

sum(is.na(idx))

stopifnot(!anyNA(idx))


# 提取对应的原始计数

count_mat <- as.matrix(
  peak_mat[idx, subtype, drop = FALSE]
)

rownames(count_mat) <- apes_id

dim(count_mat)

count_mat[1:5, 1:5]


# 8. 计算 CPM 和 log2(CPM + 1)
# ------------------------------------------------------------

cpm_mat <- sweep(
  count_mat,
  2,
  libsize,
  "/"
) * 1e6

log_signal <- log2(cpm_mat + 1)

dim(log_signal)

log_signal[1:5, 1:5]

range(log_signal)


# 释放原始大矩阵占用的内存

rm(peak_mat, count_id)

gc()


# 9. 读取 peak 在不同细胞亚型中的检出信息
# ------------------------------------------------------------

peak_call <- fread(
  "../Files/HE_peaks_by_celltypes.csv",
  drop = 1,
  data.table = FALSE
)

dim(peak_call)

peak_call[1:5, 1:10]


# 匹配 Apes_specific peaks

idx <- match(apes_id, peak_call$Peaks)

sum(is.na(idx))

stopifnot(!anyNA(idx))


# 按照之前设置的细胞亚型顺序提取数据

apes_call <- peak_call[idx, subtype, drop = FALSE]

dim(apes_call)

apes_call[1:5, 1:5]


# 10. 将 True 和 False 转换为 0/1 矩阵
# ------------------------------------------------------------

mat_01 <- sapply(
  apes_call,
  function(x) as.integer(as.logical(x))
)

rownames(mat_01) <- apes_id

dim(mat_01)

mat_01[1:5, 1:5]

table(mat_01, useNA = "ifany")


# 检查两个矩阵的行列顺序是否一致

identical(rownames(mat_01), rownames(log_signal))

identical(colnames(mat_01), colnames(log_signal))

stopifnot(
  identical(dimnames(mat_01), dimnames(log_signal)),
  !anyNA(mat_01),
  all(is.finite(log_signal))
)


# 释放原始矩阵占用的内存

rm(peak_call, apes_call)

gc()


# ============================================================
# Apes_specific peaks 分类及排序
# ============================================================


# 11. 定义 Universal peaks
# ------------------------------------------------------------

# 统计每个 peak 在多少个细胞亚型中被检出

n_open <- rowSums(mat_01)

summary(n_open)


# 沿用之前的分类标准
# 131个细胞亚型的20%四舍五入为26个
# at least 26 of the 131 cell types
# 
min_open <- round(ncol(mat_01) * 0.2)

min_open


# 在至少26个细胞亚型中检出的 peak 定义为 Universal

is_universal <- n_open >= min_open

table(is_universal)


# 12. 计算每个 peak 在各个大类中的开放数量
# ------------------------------------------------------------

open_by_major <- sapply(major_order, function(g) {

  rowSums(
    mat_01[, major == g, drop = FALSE]
  )

})

dim(open_by_major)

head(open_by_major)


# 13. 计算每个 peak 在各个大类中的开放比例
# ------------------------------------------------------------

# 每个大类包含的细胞亚型数量

major_size <- table(
  factor(major, levels = major_order)
)

major_size


# 开放比例 = 该大类中开放的亚型数量 / 该大类的全部亚型数量

open_fraction <- sweep(
  open_by_major,
  2,
  as.numeric(major_size),
  "/"
)

head(open_fraction)


# 14. 确定每个 peak 主要归属的细胞大类
# ------------------------------------------------------------

# 选择开放比例最高的细胞大类

candidate <- open_fraction == apply(
  open_fraction,
  1,
  max
)


# 查看有多少个 peak 存在多个并列的大类

table(rowSums(candidate))


# 对开放比例相同的大类，进一步比较检出亚型中的平均可及性信号

called_signal <- log_signal * mat_01

mean_signal <- sapply(major_order, function(g) {

  signal_sum <- rowSums(
    called_signal[, major == g, drop = FALSE]
  )

  signal_sum / pmax(open_by_major[, g], 1)

})

head(mean_signal)


# 仅保留开放比例最高的候选大类

mean_signal[!candidate] <- -Inf


# 选择平均可及性信号最高的大类

main_major <- max.col(
  mean_signal,
  ties.method = "first"
)


# 15. 添加 peak 分类信息
# ------------------------------------------------------------

peak_class <- major_order[main_major]

peak_class[is_universal] <- "Universal"

peak_class <- factor(
  peak_class,
  levels = c("Universal", major_order)
)

table(peak_class)


# 设置 peak 分类颜色

peak_colors <- c(
  Universal = "#243C57",
  major_colors[major_order]
)


# 16. 对 peaks 进行排序
# ------------------------------------------------------------

# 非 Universal peaks 按照所属大类中的开放亚型数量排序

sort_count <- open_by_major[
  cbind(seq_len(nrow(mat_01)), main_major)
]


# Universal peaks 按照全部开放亚型数量排序

sort_count[is_universal] <- n_open[is_universal]


# 对0/1矩阵进行层次聚类

cluster_order <- hclust(
  dist(mat_01),
  method = "complete"
)$order


# 首先按照 peak 分类排列
# 同一分类内按照开放亚型数量降序排列
# 开放数量相同时保留层次聚类的相对顺序

row_order <- cluster_order[
  order(
    peak_class[cluster_order],
    -sort_count[cluster_order]
  )
]


# 17. 整理最终绘图矩阵
# ------------------------------------------------------------

# 0/1 accessibility matrix

bin_plot <- mat_01[row_order, , drop = FALSE]


# log2(CPM + 1) matrix

log_plot <- log_signal[row_order, , drop = FALSE]


# 将可及性信号的显示上限设置为6

log_plot <- pmin(log_plot, 6)


# 查看最终绘图矩阵

dim(bin_plot)

dim(log_plot)

bin_plot[1:5, 1:5]

log_plot[1:5, 1:5]


# 两个热图使用完全相同的行列顺序

identical(
  dimnames(bin_plot),
  dimnames(log_plot)
)


# 18. 整理排序后的 peak 和细胞类型信息
# ------------------------------------------------------------

peak_ids <- rownames(bin_plot)

subtypes <- colnames(bin_plot)

row_class <- peak_class[row_order]

col_major <- factor(
  major,
  levels = major_order
)

table(row_class)

table(col_major)


# 保存 peak 分类及最终绘图顺序

peak_info <- data.frame(
  Peaks = peak_ids,
  Peak_class = row_class,
  Open_subtypes = n_open[row_order],
  Sort_count = sort_count[row_order]
)

head(peak_info)

write.csv(
  peak_info,
  "Apes_specific_peak_classification.csv",
  row.names = FALSE
)


# ============================================================
# 准备热图注释信息
# ============================================================


# 19. 提取排序后的 peak 注释信息
# ------------------------------------------------------------

idx <- match(peak_ids, peak_meta$Peaks)

stopifnot(!anyNA(idx))

meta <- peak_meta[idx, , drop = FALSE]

head(meta)

identical(meta$Peaks, peak_ids)


# 20. 准备右侧四列注释信息
# ------------------------------------------------------------

# TE overlap
# Conservation
# Mappability
# Gini score


# 使用全部 peaks 的 phastCons100way 中位数作为阈值

cons_median <- median(
  peak_meta$phastCons100way,
  na.rm = TRUE
)

cons_median


# TE annotation

TE <- ifelse(
  meta$TE_overlap == "TE_element",
  "TE element",
  "Other"
)


# Conservation annotation

Conservation <- ifelse(
  is.na(meta$phastCons100way),
  "Missing",
  ifelse(
    meta$phastCons100way > cons_median,
    "Above median",
    "At or below median"
  )
)


# Mappability annotation

Alignment <- ifelse(
  meta$CRE_Mappability_50bp > 0.9,
  "> 0.9",
  "<= 0.9"
)


# Gini score

Gini <- meta$Gini_score


# 合并四列注释信息

track_anno <- data.frame(
  TE = TE,
  Conservation = Conservation,
  Alignment = Alignment,
  Gini = Gini,
  row.names = peak_ids
)

head(track_anno)

table(track_anno$TE)

table(track_anno$Conservation)

table(track_anno$Alignment)

summary(track_anno$Gini)


# 21. 设置右侧注释颜色
# ------------------------------------------------------------

right_anno <- rowAnnotation(

  df = track_anno,

  col = list(

    TE = c(
      "TE element" = "#BEBEBE",
      "Other" = "#43A5D8"
    ),

    Conservation = c(
      "Above median" = "#F5F5F5",
      "At or below median" = "#968EC1",
      "Missing" = "#65717C"
    ),

    Alignment = c(
      "> 0.9" = "#EBF5EA",
      "<= 0.9" = "#ED7760"
    ),

    Gini = colorRamp2(
      seq(0, 1, length.out = 5),
      c("#120359",
        "#790089",
        "#CC2B5E",
        "#F26B2B",
        "#FFEB00")
    )

  ),

  simple_anno_size = unit(3, "mm"),

  annotation_name_side = "bottom",

  annotation_name_rot = 90
)


# 22. 设置顶部细胞大类注释
# ------------------------------------------------------------

top_anno1 <- HeatmapAnnotation(

  Major = col_major,

  col = list(
    Major = major_colors
  ),

  show_annotation_name = FALSE,

  show_legend = TRUE
)


# 第二张热图使用相同颜色，不重复显示图例

top_anno2 <- HeatmapAnnotation(

  Major = col_major,

  col = list(
    Major = major_colors
  ),

  show_annotation_name = FALSE,

  show_legend = FALSE
)


# 23. 设置左侧 peak 分类注释
# ------------------------------------------------------------

left_anno <- rowAnnotation(

  Peak_class = row_class,

  col = list(
    Peak_class = peak_colors
  ),

  simple_anno_size = unit(3, "mm")
)


# ============================================================
# 绘制 Accessibility heatmap
# ============================================================


# 24. 绘制左侧0/1可及性热图
# ------------------------------------------------------------

ht_bin <- Heatmap(

  bin_plot,

  name = "Accessibility",

  col = c(
    "0" = "#E8F5E9",
    "1" = "#FF0000"
  ),

  heatmap_legend_param = list(
    at = c(0, 1),
    labels = c("Closed", "Open")
  ),

  top_annotation = top_anno1,

  left_annotation = left_anno,

  cluster_rows = FALSE,

  cluster_columns = FALSE,

  show_row_names = FALSE,

  show_column_names = FALSE,

  use_raster = TRUE,

  raster_quality = 8
)


# 25. 绘制右侧 log2(CPM + 1) 可及性热图
# ------------------------------------------------------------

signal_color <- colorRamp2(
  c(0, 2, 4, 6),
  c("#F7FBFF",
    "#9ECAE1",
    "#3182BD",
    "#3F007D")
)


ht_log <- Heatmap(

  log_plot,

  name = "log2(CPM + 1)",

  col = signal_color,

  heatmap_legend_param = list(
    at = c(0, 2, 4, 6)
  ),

  top_annotation = top_anno2,

  right_annotation = right_anno,

  cluster_rows = FALSE,

  cluster_columns = FALSE,

  show_row_names = FALSE,

  show_column_names = FALSE,

  use_raster = TRUE,

  raster_quality = 8
)


# 26. 将两张热图拼在一起
# ------------------------------------------------------------

ht_all <- ht_bin + ht_log

draw(
  ht_all,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)


# 27. 在连续可及性热图中添加黑色矩形框
# ------------------------------------------------------------

nr <- nrow(log_plot)

nc <- ncol(log_plot)


# 每个大类对应一个矩形框
# Universal peaks 对应全部细胞亚型

add_box <- function() {

  decorate_heatmap_body("log2(CPM + 1)", {

    for (g in c("Universal", major_order)) {

      rows <- which(row_class == g)

      if (g == "Universal") {

        cols <- seq_len(nc)

      } else {

        cols <- which(col_major == g)

      }

      if (length(rows) == 0 || length(cols) == 0) next

      grid.rect(

        x = (min(cols) - 1) / nc,

        y = 1 - (min(rows) - 1) / nr,

        width = length(cols) / nc,

        height = length(rows) / nr,

        just = c("left", "top"),

        default.units = "npc",

        gp = gpar(
          fill = NA,
          col = "#454545",
          lwd = 1.5
        )

      )

    }

  })

}

add_box()


# 28. 保存最终热图 PDF
# ------------------------------------------------------------

pdf(
  "Apes_specific_accessibility_heatmap.pdf",
  width = 9.32,
  height = 8.06,
  useDingbats = FALSE
)

draw(
  ht_all,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

add_box()

dev.off()


# 29. 保存最终热图 PNG
# ------------------------------------------------------------

ragg::agg_png(
  "Apes_specific_accessibility_heatmap.png",
  width = 9.32,
  height = 8.06,
  units = "in",
  res = 300,
  background = "white"
)

draw(
  ht_all,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

add_box()

dev.off()


# 30. 保存最终绘图数据
# ------------------------------------------------------------

saveRDS(
  list(
    peak_call = bin_plot,
    log2_cpm = log_signal[row_order, , drop = FALSE],
    log2_cpm_cap6 = log_plot,
    peak_class = row_class,
    cell_major = col_major,
    peak_annotation = track_anno,
    peak_info = peak_info
  ),
  "Apes_specific_accessibility_heatmap_data.rds"
)