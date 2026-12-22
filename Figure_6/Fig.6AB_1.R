# ============================================================
# Accessibility heatmaps of HAQER, HAR and hCONDEL
# ============================================================


# 1. 加载需要的包
# ------------------------------------------------------------

Sys.umask("022")

library(data.table)
library(GenomicRanges)
library(grid)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list3")


# 2. 设置原始 BED 文件路径
# ------------------------------------------------------------

bed_dir <- "/home/sunkeyong/Human_em/Cross_species/HAR_HAQER_hCONDEL"


# 读取 HAQER

HAQER <- fread(
  file.path(bed_dir, "HAQERs.merged.sort.merged.hg38.bed"),
  header = FALSE,
  select = 1:3,
  data.table = FALSE
)


# 读取 HAR

HAR <- fread(
  file.path(bed_dir, "HAR.merged.sort.unique.merged.hg38.bed"),
  header = FALSE,
  select = 1:3,
  data.table = FALSE
)


# 读取 hCONDEL

hCONDEL <- fread(
  file.path(bed_dir, "hg38_hCONDEL_bed.bed"),
  header = FALSE,
  select = 1:3,
  data.table = FALSE
)


# 设置列名

colnames(HAQER) <- c("chr", "start", "end")

colnames(HAR) <- c("chr", "start", "end")

colnames(hCONDEL) <- c("chr", "start", "end")


# 查看各个数据集的区域数量

dim(HAQER)

dim(HAR)

dim(hCONDEL)

# HAQER     3142
# HAR       3167
# hCONDEL  10032


# 3. 将三个数据集放入一个 list
# ------------------------------------------------------------

element_list <- list(

  HAQER = HAQER,

  HAR = HAR,

  hCONDEL = hCONDEL

)


# 设置最小重叠长度

min_overlap <- c(

  HAQER = 10L,

  HAR = 10L,

  hCONDEL = 1L

)


# 4. 读取全部 cCRE 的原始 count matrix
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

peak_id <- paste0(
  peak_mat$chr, ":",
  peak_mat$start, "-",
  peak_mat$end
)

head(peak_id)

length(peak_id)

# 1016382 cCREs


# 5. 构建全部 cCRE 的 GRanges 对象
# ------------------------------------------------------------

# BED 坐标转换为 GRanges 坐标
# start 加 1，end 保持不变

gr_peak <- GRanges(

  seqnames = peak_mat$chr,

  ranges = IRanges(
    start = peak_mat$start + 1L,
    end = peak_mat$end
  )

)

gr_peak


# ============================================================
# Calculate overlaps between evolutionary elements and cCREs
# ============================================================


# 6. 分别计算 HAQER、HAR 和 hCONDEL 与 cCRE 的交集
# ------------------------------------------------------------

peak_list <- list()

element_hit_list <- list()

overlap_summary <- list()


for (i in names(element_list)) {

  bed <- element_list[[i]]


  # 将进化元件转换为 GRanges

  gr_element <- GRanges(

    seqnames = bed$chr,

    ranges = IRanges(
      start = bed$start + 1L,
      end = bed$end
    )

  )


  # 计算交集

  hits <- findOverlaps(

    gr_peak,

    gr_element,

    minoverlap = min_overlap[[i]],

    ignore.strand = TRUE

  )


  # 提取与进化元件重叠的 cCRE

  peak_index <- sort(unique(queryHits(hits)))


  # 提取与 cCRE 重叠的进化元件

  element_index <- sort(unique(subjectHits(hits)))


  # HAQER 和 HAR 沿用旧版 BED 文件的字典排序

  if (i %in% c("HAQER", "HAR")) {

    bed_key <- paste(
      peak_mat$chr[peak_index],
      peak_mat$start[peak_index],
      peak_mat$end[peak_index],
      sep = "\t"
    )

    peak_index <- peak_index[
      order(bed_key, method = "radix")
    ]

  }


  # 保存重叠的 cCRE ID

  peak_list[[i]] <- peak_id[peak_index]


  # 保存重叠的进化元件

  element_hit_list[[i]] <- bed[element_index, ]


  # 统计交集结果

  overlap_summary[[i]] <- data.frame(

    Element = i,

    Element_total = nrow(bed),

    Element_overlap = length(element_index),

    Element_percent = 100 * length(element_index) / nrow(bed),

    cCRE_total = length(peak_id),

    cCRE_overlap = length(peak_index),

    cCRE_percent = 100 * length(peak_index) / length(peak_id)

  )

}


# 7. 查看交集统计结果
# ------------------------------------------------------------

overlap_df <- do.call(rbind, overlap_summary)

rownames(overlap_df) <- NULL

overlap_df


# 查看各组重叠的 cCRE 数量

sapply(peak_list, length)

# HAQER      796
# HAR       2061
# hCONDEL   3648


# 查看各组重叠的进化元件数量

sapply(element_hit_list, nrow)

# HAQER      699
# HAR       1946
# hCONDEL   3687


# 8. 保存交集统计结果
# ------------------------------------------------------------

write.csv(
  overlap_df,
  "HAQER_HAR_hCONDEL_overlap_summary.csv",
  row.names = FALSE
)


# 分别保存每组重叠的 cCRE ID

for (i in names(peak_list)) {

  write.csv(

    data.frame(
      Peaks = peak_list[[i]]
    ),

    paste0(i, "_overlap_cCRE.csv"),

    row.names = FALSE

  )

}


# ============================================================
# Prepare accessibility matrices
# ============================================================


# 9. 提取131个细胞亚型的名称
# ------------------------------------------------------------

subtype <- grep(

  "^C[0-9]+\\.[0-9]+$",

  colnames(peak_mat),

  value = TRUE

)

length(subtype)

head(subtype)


# 10. 设置细胞大类的排列顺序和颜色
# ------------------------------------------------------------

major_order <- paste0("C", 1:11)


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


# 提取细胞大类

major <- sub("\\..*$", "", subtype)


# 提取亚型编号

subtype_num <- as.integer(
  sub("^.*\\.", "", subtype)
)


# 按照 C1-C11 和亚型编号进行排序

col_order <- order(

  match(major, major_order),

  subtype_num

)

subtype <- subtype[col_order]

major <- major[col_order]

subtype

table(major)


# 每个大类包含的细胞亚型数量

major_size <- as.numeric(
  table(
    factor(major, levels = major_order)
  )
)

major_size

stopifnot(
  length(subtype) == 131,
  all(major_size > 0)
)


# 11. 计算各个细胞亚型的 library size
# ------------------------------------------------------------

# 使用全部 cCRE 的原始计数计算 CPM 分母

libsize <- colSums(
  peak_mat[, subtype, drop = FALSE]
)

head(libsize)

stopifnot(all(libsize > 0))


# 12. 提取三个数据集涉及的全部 cCRE
# ------------------------------------------------------------

all_peaks <- unique(
  unlist(peak_list, use.names = FALSE)
)

length(all_peaks)


# 匹配原始 count matrix

idx <- match(all_peaks, peak_id)

sum(is.na(idx))

stopifnot(!anyNA(idx))


# 提取原始计数矩阵

count_mat <- as.matrix(
  peak_mat[idx, subtype, drop = FALSE]
)

rownames(count_mat) <- all_peaks

dim(count_mat)

count_mat[1:5, 1:5]


# 13. 计算 CPM 和 log2(CPM + 1)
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

rm(peak_mat, gr_peak)

gc()


# 14. 读取不同细胞亚型中的 peak call 信息
# ------------------------------------------------------------

peak_call <- fread(

  "../Files/HE_peaks_by_celltypes.csv",

  select = c("Peaks", subtype),

  data.table = FALSE

)

dim(peak_call)

peak_call[1:5, 1:10]


# 匹配三个数据集涉及的 cCRE

idx <- match(all_peaks, peak_call$Peaks)

sum(is.na(idx))

stopifnot(!anyNA(idx))


# 提取对应的 peak call 信息

call_df <- peak_call[idx, subtype, drop = FALSE]


# 15. 将 True 和 False 转换为0/1矩阵
# ------------------------------------------------------------

mat_01 <- sapply(

  call_df,

  function(x) as.integer(as.logical(x))

)

rownames(mat_01) <- all_peaks

dim(mat_01)

mat_01[1:5, 1:5]

table(mat_01, useNA = "ifany")


# 检查两个矩阵的行列是否一致

identical(
  dimnames(mat_01),
  dimnames(log_signal)
)

stopifnot(

  identical(dimnames(mat_01), dimnames(log_signal)),

  !anyNA(mat_01),

  all(is.finite(log_signal))

)


rm(peak_call, call_df)

gc()


# ============================================================
# Classification and ordering of cCREs
# ============================================================


# 16. 分别对三个数据集的 cCRE 进行分类和排序
# ------------------------------------------------------------

bin_list <- list()

signal_list <- list()

class_list <- list()


for (i in names(peak_list)) {


  # 提取当前数据集的 cCRE

  peaks <- peak_list[[i]]


  # 提取0/1矩阵

  mat_bin <- mat_01[peaks, , drop = FALSE]


  # 提取连续可及性信号

  mat_log <- log_signal[peaks, , drop = FALSE]


  # 统计每个 cCRE 在多少个亚型中开放

  n_open <- rowSums(mat_bin)


  # 定义 Universal cCREs

  min_open <- round(ncol(mat_bin) * 0.2)

  is_universal <- n_open >= min_open


  # 计算每个 cCRE 在各个大类中的开放数量

  open_by_major <- sapply(major_order, function(g) {

    rowSums(
      mat_bin[, major == g, drop = FALSE]
    )

  })


  # 计算各个大类的开放比例

  open_fraction <- sweep(

    open_by_major,

    2,

    major_size,

    "/"

  )


  # 选择开放比例最高的大类

  candidate <- open_fraction == apply(
    open_fraction,
    1,
    max
  )


  # 开放比例相同时，比较检出亚型的平均可及性信号

  called_signal <- mat_log * mat_bin


  mean_signal <- sapply(major_order, function(g) {

    signal_sum <- rowSums(
      called_signal[, major == g, drop = FALSE]
    )

    signal_sum / pmax(open_by_major[, g], 1)

  })


  mean_signal[!candidate] <- -Inf


  main_major <- max.col(
    mean_signal,
    ties.method = "first"
  )


  # 确定最终的 cCRE 分类

  peak_class <- major_order[main_major]

  peak_class[is_universal] <- "Universal"

  peak_class[n_open == 0] <- "No call"


  peak_class <- factor(

    peak_class,

    levels = c(
      "Universal",
      major_order,
      "No call"
    )

  )


  # 计算组内排序使用的开放亚型数量

  sort_count <- open_by_major[
    cbind(seq_len(nrow(mat_bin)), main_major)
  ]


  # Universal 按全部开放亚型数量排序

  sort_count[is_universal] <- n_open[is_universal]


  # 对0/1矩阵进行层次聚类

  open_rows <- which(n_open > 0)

  cluster_rank <- seq_len(nrow(mat_bin))


  if (length(open_rows) > 1) {

    hc <- hclust(

      dist(mat_bin[open_rows, , drop = FALSE]),

      method = "complete"

    )

    cluster_rank[open_rows[hc$order]] <- seq_along(open_rows)

  }


  # 首先按 cCRE 分类排序
  # 然后按开放亚型数量降序排列
  # 开放数量相同时保留层次聚类顺序

  row_order <- order(

    peak_class,

    -sort_count,

    cluster_rank

  )


  # 保存排序以后的0/1矩阵

  bin_list[[i]] <- mat_bin[
    row_order, , drop = FALSE
  ]


  # 保存排序以后的连续可及性矩阵

  signal_list[[i]] <- mat_log[
    row_order, , drop = FALSE
  ]


  # 保存排序以后的 cCRE 分类信息

  class_list[[i]] <- data.frame(

    Peaks = peaks[row_order],

    Peak_class = peak_class[row_order],

    Open_subtypes = n_open[row_order],

    Sort_count = sort_count[row_order]

  )


  print(i)

  print(table(peak_class))

}


# 17. 查看各个数据集的 cCRE 分类结果
# ------------------------------------------------------------

table(class_list[["HAQER"]]$Peak_class)

table(class_list[["HAR"]]$Peak_class)

table(class_list[["hCONDEL"]]$Peak_class)


# 查看各组 Universal cCREs 的数量

sapply(class_list, function(x) {

  sum(x$Peak_class == "Universal")

})


# 18. 保存 cCRE 分类结果
# ------------------------------------------------------------

for (i in names(class_list)) {

  write.csv(

    class_list[[i]],

    paste0(i, "_cCRE_classification.csv"),

    row.names = FALSE

  )

}


# 汇总各个细胞大类中的 cCRE 数量

class_summary <- sapply(class_list, function(x) {

  table(x$Peak_class)

})

class_summary


write.csv(
  class_summary,
  "HAQER_HAR_hCONDEL_cCRE_classification_summary.csv"
)


# ============================================================
# Draw accessibility heatmaps
# ============================================================


# 19. 设置热图颜色
# ------------------------------------------------------------

# 0/1矩阵颜色

call_colors <- c(

  "#E8F5E9",

  "#FF0000"

)


# 连续可及性信号颜色

signal_colors <- colorRampPalette(

  c(
    "#F7FBFF",
    "#A6CEE3",
    "#009ABE",
    "#0053A2",
    "#44006F"
  )

)(256)


# 连续信号热图的显示上限

signal_max <- 8


# 20. 定义热图绘图函数
# ------------------------------------------------------------

draw_heatmap <- function(element) {


  # 提取当前数据集的矩阵

  mat_bin <- bin_list[[element]]

  mat_log <- signal_list[[element]]

  peak_class <- class_list[[element]]$Peak_class


  # 提取进化元件和 cCRE 的数量

  info <- overlap_summary[[element]]


  # 设置图标题

  main_title <- paste0(

    element,

    " (",

    format(info$Element_overlap, big.mark = ",", trim = TRUE),

    "/",

    format(info$Element_total, big.mark = ",", trim = TRUE),

    ")"

  )


  # 设置纵坐标标题

  y_title <- paste0(

    "cCREs (",

    format(info$cCRE_overlap, big.mark = ",", trim = TRUE),

    "/",

    format(info$cCRE_total, big.mark = ",", trim = TRUE),

    ")"

  )


  # 将0/1矩阵转换为颜色矩阵

  bin_color <- matrix(

    call_colors[mat_bin + 1L],

    nrow = nrow(mat_bin),

    ncol = ncol(mat_bin)

  )


  # 将连续可及性信号的显示上限设置为8

  signal_index <- 1L + round(

    pmin(mat_log, signal_max) / signal_max * 255

  )


  log_color <- matrix(

    signal_colors[signal_index],

    nrow = nrow(mat_log),

    ncol = ncol(mat_log)

  )


  # 转换为栅格图像

  bin_raster <- as.raster(bin_color)

  log_raster <- as.raster(log_color)


  # 计算各个细胞大类在热图中的宽度和中心位置

  col_width <- major_size / ncol(mat_bin)

  col_center <- cumsum(col_width) - col_width / 2


  # 计算各个 cCRE 分类的高度和中心位置

  group_height <- as.numeric(
    table(peak_class)
  ) / nrow(mat_bin)

  group_center <- 1 - cumsum(group_height) + group_height / 2


  # 选择需要添加矩形框的大类
  # Universal 和 No call 不添加组内矩形框

  boxed <- which(
    group_height[2:12] > 0
  )


  # 创建画布

  grid.newpage()


  # 添加主标题

  grid.text(

    main_title,

    x = 0.5,

    y = 0.965,

    gp = gpar(
      fontsize = 12,
      fontface = "bold"
    )

  )


  # 添加左侧纵坐标标题

  grid.text(

    y_title,

    x = 0.025,

    y = 0.53,

    rot = 90,

    gp = gpar(fontsize = 8)

  )


  # 设置两个热图的位置

  panel_left <- c(0.065, 0.53)

  panel_width <- 0.445

  panel_height <- 0.70

  panel_bottom <- 0.18


  # 设置两个子图的标题

  panel_title <- c(
    "Accessibility",
    "log2(CPM + 1)"
  )


  # 设置两个子图的数据

  panel_data <- list(
    bin_raster,
    log_raster
  )


  # 分别绘制左右两个热图

  for (j in 1:2) {


    # 添加子图标题

    grid.text(

      panel_title[j],

      x = panel_left[j] + panel_width / 2,

      y = 0.925,

      gp = gpar(fontsize = 8)

    )


    # 添加顶部细胞大类颜色注释

    grid.rect(

      x = panel_left[j] + col_center * panel_width,

      y = 0.895,

      width = col_width * panel_width,

      height = 0.018,

      gp = gpar(

        fill = major_colors[major_order],

        col = NA

      )

    )


    # 设置热图绘图区域

    pushViewport(

      viewport(

        x = panel_left[j],

        y = panel_bottom,

        width = panel_width,

        height = panel_height,

        just = c("left", "bottom")

      )

    )


    # 绘制热图

    grid.raster(

      panel_data[[j]],

      width = unit(1, "npc"),

      height = unit(1, "npc"),

      interpolate = FALSE

    )


    # 添加热图外边框

    grid.rect(

      gp = gpar(

        fill = NA,

        col = "#303030",

        lwd = 0.7

      )

    )


    # 添加各细胞大类对应的矩形框

    grid.rect(

      x = col_center[boxed],

      y = group_center[boxed + 1L],

      width = col_width[boxed],

      height = group_height[boxed + 1L],

      gp = gpar(

        fill = NA,

        col = "#303030",

        lwd = 0.55

      )

    )


    popViewport()

  }


  # 添加横坐标标题

  grid.text(

    paste0(ncol(mat_bin), " human cell subtypes"),

    x = 0.5,

    y = 0.15,

    gp = gpar(fontsize = 8)

  )


  # 添加0/1矩阵的图例

  grid.rect(

    x = c(0.18, 0.33),

    y = 0.105,

    width = unit(3, "mm"),

    height = unit(3, "mm"),

    gp = gpar(

      fill = call_colors,

      col = "#444444",

      lwd = 0.5

    )

  )


  grid.text(

    c("Closed", "Open"),

    x = c(0.20, 0.35),

    y = 0.105,

    just = "left",

    gp = gpar(fontsize = 8)

  )


  # 添加连续信号的颜色图例

  grid.raster(

    as.raster(
      matrix(signal_colors, nrow = 1)
    ),

    x = 0.75,

    y = 0.115,

    width = unit(0.31, "npc"),

    height = unit(1.8, "mm"),

    interpolate = FALSE

  )


  # 连续信号图例刻度

  signal_labels <- c(

    "0",

    "2",

    "4",

    "6",

    if (max(mat_log) > 8) "8+" else "8"

  )


  grid.text(

    signal_labels,

    x = seq(0.595, 0.905, length.out = 5),

    y = 0.085,

    gp = gpar(fontsize = 8)

  )


  # 添加 C1-C11 颜色图例

  legend_x <- seq(

    0.07,

    0.91,

    length.out = length(major_order)

  )


  grid.rect(

    x = legend_x,

    y = 0.035,

    width = unit(2.5, "mm"),

    height = unit(2.5, "mm"),

    gp = gpar(

      fill = major_colors[major_order],

      col = NA

    )

  )


  grid.text(

    major_order,

    x = legend_x + 0.015,

    y = 0.035,

    just = "left",

    gp = gpar(fontsize = 8)

  )

}


# ============================================================
# Draw HAQER, HAR and hCONDEL heatmaps
# ============================================================


# 21. HAQER heatmap
# ------------------------------------------------------------

draw_heatmap("HAQER")


# 22. HAR heatmap
# ------------------------------------------------------------

draw_heatmap("HAR")


# 23. hCONDEL heatmap
# ------------------------------------------------------------

draw_heatmap("hCONDEL")


# ============================================================
# Save heatmaps
# ============================================================


# 24. 分别保存三个热图的 PDF
# ------------------------------------------------------------

for (i in names(element_list)) {

  pdf(

    file = paste0(i, "_accessibility_heatmap.pdf"),

    width = 7.64,

    height = 5.89,

    useDingbats = FALSE

  )

  draw_heatmap(i)

  dev.off()

}


# 25. 分别保存三个热图的 PNG
# ------------------------------------------------------------

for (i in names(element_list)) {

  ragg::agg_png(

    filename = paste0(i, "_accessibility_heatmap.png"),

    width = 7.64,

    height = 5.89,

    units = "in",

    res = 300,

    background = "white"

  )

  draw_heatmap(i)

  dev.off()

}


# 26. 保存最终绘图数据
# ------------------------------------------------------------

saveRDS(

  list(

    overlap_summary = overlap_df,

    peak_list = peak_list,

    element_hit_list = element_hit_list,

    peak_call = bin_list,

    log2_CPM = signal_list,

    peak_class = class_list,

    subtype = subtype,

    major = major,

    major_order = major_order,

    major_colors = major_colors

  ),

  "HAQER_HAR_hCONDEL_accessibility_heatmap_data.rds"

)