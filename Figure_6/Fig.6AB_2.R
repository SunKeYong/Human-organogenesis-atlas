# ============================================================
# Universal cCREs in HAR and hCONDEL
# Comparison of accessibility in C3 and C10
# ============================================================


# 1. 完全清空环境变量
# ------------------------------------------------------------

rm(list = ls(all.names = TRUE))

gc()

Sys.umask("022")


# 2. 加载需要的包
# ------------------------------------------------------------

library(data.table)
library(GenomicRanges)
library(ggplot2)


# 3. 设置工作目录
# ------------------------------------------------------------

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list4")

bed_dir <- "/home/sunkeyong/Human_em/Cross_species/HAR_HAQER_hCONDEL"


# ============================================================
# Part 1. Calculate overlaps between HAR, hCONDEL and cCREs
# ============================================================


# 4. 读取全部 cCRE 坐标
# ------------------------------------------------------------

peak_meta <- fread(
  "../Files/HE_peak_by_celltype_raw_matrix.tsv",
  select = c("chr", "start", "end"),
  data.table = FALSE
)

head(peak_meta)

dim(peak_meta)


# 构建 peak ID

peak_meta$Peaks <- paste0(
  peak_meta$chr, ":",
  peak_meta$start, "-",
  peak_meta$end
)

head(peak_meta)

length(unique(peak_meta$Peaks))

# 1016382


# 5. 读取 HAR 和 hCONDEL 原始 BED 文件
# ------------------------------------------------------------

HAR <- fread(
  file.path(bed_dir, "HAR.merged.sort.unique.merged.hg38.bed"),
  header = FALSE,
  select = 1:3,
  data.table = FALSE
)

hCONDEL <- fread(
  file.path(bed_dir, "hg38_hCONDEL_bed.bed"),
  header = FALSE,
  select = 1:3,
  data.table = FALSE
)

colnames(HAR) <- c("chr", "start", "end")

colnames(hCONDEL) <- c("chr", "start", "end")

head(HAR)

head(hCONDEL)

dim(HAR)

dim(hCONDEL)

# HAR       3167
# hCONDEL  10032


# 6. 将三个数据集转换为 GRanges 对象
# ------------------------------------------------------------

# 全部 cCREs

gr_peak <- GRanges(
  seqnames = peak_meta$chr,
  ranges = IRanges(
    start = peak_meta$start + 1L,
    end = peak_meta$end
  )
)


# HAR

gr_HAR <- GRanges(
  seqnames = HAR$chr,
  ranges = IRanges(
    start = HAR$start + 1L,
    end = HAR$end
  )
)


# hCONDEL

gr_hCONDEL <- GRanges(
  seqnames = hCONDEL$chr,
  ranges = IRanges(
    start = hCONDEL$start + 1L,
    end = hCONDEL$end
  )
)


# 7. 计算 HAR 与全部 cCREs 的交集
# ------------------------------------------------------------

# 至少重叠10 bp

hits_HAR <- findOverlaps(
  gr_peak,
  gr_HAR,
  minoverlap = 10L,
  ignore.strand = TRUE
)


# 提取重叠的 cCRE 行号

HAR_index <- unique(queryHits(hits_HAR))

length(HAR_index)

# 2061


# 查看重叠的 HAR 数量

length(unique(subjectHits(hits_HAR)))

# 1946


# 8. 计算 hCONDEL 与全部 cCREs 的交集
# ------------------------------------------------------------

# 至少重叠1 bp

hits_hCONDEL <- findOverlaps(
  gr_peak,
  gr_hCONDEL,
  minoverlap = 1L,
  ignore.strand = TRUE
)


# 提取重叠的 cCRE 行号

hCONDEL_index <- unique(queryHits(hits_hCONDEL))

length(hCONDEL_index)

# 3648


# 查看重叠的 hCONDEL 数量

length(unique(subjectHits(hits_hCONDEL)))

# 3687


# 9. 直接在 peak_meta 中标记 HAR 和 hCONDEL
# ------------------------------------------------------------

peak_meta$in_HAR <- FALSE

peak_meta$in_HAR[HAR_index] <- TRUE


peak_meta$in_hCONDEL <- FALSE

peak_meta$in_hCONDEL[hCONDEL_index] <- TRUE


# 检查标记结果

table(peak_meta$in_HAR)

table(peak_meta$in_hCONDEL)

table(
  peak_meta$in_HAR,
  peak_meta$in_hCONDEL
)


# 与之前的热图结果核对

stopifnot(
  nrow(peak_meta) == 1016382,
  sum(peak_meta$in_HAR) == 2061,
  sum(peak_meta$in_hCONDEL) == 3648
)


# ============================================================
# Part 2. Calculate accessibility of all cCREs
# ============================================================


# 10. 读取 peak call 矩阵
# ------------------------------------------------------------

peak_call <- fread(
  "../Files/HE_peaks_by_celltypes.csv",
  drop = 1,
  data.table = FALSE
)

dim(peak_call)

peak_call[1:5, 1:10]


# 11. 根据 peak ID 匹配
# ------------------------------------------------------------

idx <- match(
  peak_meta$Peaks,
  peak_call$Peaks
)

sum(is.na(idx))

# 0

stopifnot(!anyNA(idx))


# 12. 提取全部细胞亚型名称
# ------------------------------------------------------------

subtype <- grep(
  "^C[0-9]+\\.[0-9]+$",
  colnames(peak_call),
  value = TRUE
)

length(subtype)

major <- sub("\\..*$", "", subtype)

table(major)


# 13. 分别提取 C3、C10 和其他细胞亚型
# ------------------------------------------------------------

C3_cols <- subtype[major == "C3"]

C10_cols <- subtype[major == "C10"]

other_cols <- subtype[
  !major %in% c("C3", "C10")
]


C3_cols

C10_cols

length(C3_cols)

length(C10_cols)

length(other_cols)

# C3       5
# C10     14
# Other  112


stopifnot(
  length(C3_cols) == 5,
  length(C10_cols) == 14,
  length(other_cols) == 112
)


# 14. 统计每个 cCRE 在多少个细胞亚型中开放
# ------------------------------------------------------------

count_open <- function(cols) {

  n <- integer(nrow(peak_meta))

  for (i in cols) {

    x <- peak_call[[i]][idx]

    if (!is.logical(x)) {

      x <- tolower(as.character(x))

      stopifnot(
        all(x %in% c("true", "false", "1", "0"))
      )

      x <- x %in% c("true", "1")

    }

    stopifnot(!anyNA(x))

    n <- n + as.integer(x)

  }

  return(n)

}


# 15. 分别统计 C3、C10 和其他细胞亚型的开放数量
# ------------------------------------------------------------

peak_meta$open_C3 <- count_open(C3_cols)

peak_meta$open_C10 <- count_open(C10_cols)

peak_meta$open_other <- count_open(other_cols)


# 计算全部131个亚型中的开放数量

peak_meta$open_total <- (
  peak_meta$open_C3 +
  peak_meta$open_C10 +
  peak_meta$open_other
)


head(peak_meta)

summary(peak_meta$open_C3)

summary(peak_meta$open_C10)

summary(peak_meta$open_other)

summary(peak_meta$open_total)


# 释放大矩阵占用的内存

rm(peak_call, gr_peak, gr_HAR, gr_hCONDEL)

gc()


# ============================================================
# Part 3. Define Universal cCREs
# ============================================================


# 16. 提取 Universal cCREs
# ------------------------------------------------------------

# 131个亚型的20%四舍五入为26

min_open <- round(length(subtype) * 0.2)

min_open


universal <- subset(
  peak_meta,
  open_total >= min_open
)

rownames(universal) <- NULL

dim(universal)

head(universal)


# 17. 检查 HAR 和 hCONDEL 中的 Universal cCREs 数量
# ------------------------------------------------------------

table(universal$in_HAR)

table(universal$in_hCONDEL)


universal_summary <- data.frame(

  Universal_cCREs = nrow(universal),

  HAR_Universal = sum(universal$in_HAR),

  hCONDEL_Universal = sum(universal$in_hCONDEL)

)

universal_summary


# 预期结果
# Universal_cCREs       111157
# HAR_Universal            373
# hCONDEL_Universal        533


stopifnot(

  nrow(universal) == 111157,

  sum(universal$in_HAR) == 373,

  sum(universal$in_hCONDEL) == 533

)


# 18. 定义 C3 和 C10 中不开放的 cCRE
# ------------------------------------------------------------

# C3 全部5个亚型中均未检出

universal$no_C3 <- universal$open_C3 == 0


# C10 全部14个亚型中均未检出

universal$no_C10 <- universal$open_C10 == 0


# C3 和 C10 全部19个亚型中均未检出

universal$no_C3_C10 <- (
  universal$open_C3 == 0 &
  universal$open_C10 == 0
)


head(universal)


# 19. 查看未进行背景匹配之前的比例
# ------------------------------------------------------------

# HAR

aggregate(

  cbind(no_C3, no_C10, no_C3_C10) ~ in_HAR,

  data = universal,

  FUN = function(x) mean(x) * 100

)


# hCONDEL

aggregate(

  cbind(no_C3, no_C10, no_C3_C10) ~ in_hCONDEL,

  data = universal,

  FUN = function(x) mean(x) * 100

)


# 20. 保存 Universal cCREs 数据
# ------------------------------------------------------------

fwrite(
  universal,
  "Universal_cCREs_accessibility.csv"
)

write.csv(
  universal_summary,
  "Universal_cCREs_summary.csv",
  row.names = FALSE
)


# ============================================================
# Part 4. Matched background analysis
# ============================================================


# 21. 检查背景匹配分层
# ------------------------------------------------------------

# 使用除C3和C10以外的112个亚型的开放数量进行匹配

HAR_strata <- table(
  universal$open_other,
  universal$in_HAR
)

hCONDEL_strata <- table(
  universal$open_other,
  universal$in_hCONDEL
)


# 查看同时包含目标组和背景组的分层数量

sum(
  HAR_strata[, "TRUE"] > 0 &
  HAR_strata[, "FALSE"] > 0
)

# 87


sum(
  hCONDEL_strata[, "TRUE"] > 0 &
  hCONDEL_strata[, "FALSE"] > 0
)

# 95


# ============================================================
# 22. 定义背景匹配及统计检验函数
# ============================================================

matched_test <- function(breadth, target, no_call) {


  # 整理输入数据

  dat <- data.table(

    breadth = breadth,

    is_target = target,

    is_closed = no_call

  )


  # 按照其他112个亚型的开放数量进行分层

  strata <- dat[, .(

    n_target = sum(is_target),

    n_bg = sum(!is_target),

    no_target = sum(is_target & is_closed),

    no_bg = sum(!is_target & is_closed)

  ), by = breadth]


  # 保留同时存在目标组和背景组的分层

  matched <- strata[

    n_target > 0 & n_bg > 0

  ]


  if (nrow(matched) == 0) {

    stop("没有可匹配的背景分层，请检查目标组标记")

  }


  # 匹配后的目标组数量

  n <- sum(matched$n_target)


  # 目标组中不开放的比例

  target_rate <- sum(matched$no_target) / n


  # 匹配背景中不开放的比例
  # 按照每层目标 cCRE 的数量进行加权

  bg_rate <- sum(

    matched$n_target *
    matched$no_bg /
    matched$n_bg

  ) / n


  # 提取同时存在开放和不开放 cCRE 的有效分层

  informative <- matched[

    no_target + no_bg > 0 &

    no_target + no_bg < n_target + n_bg

  ]


  # 构建每个分层的2×2列联表

  fit <- NULL


  if (nrow(informative) > 0) {


    counts <- with(

      informative,

      rbind(

        no_target,

        no_bg,

        n_target - no_target,

        n_bg - no_bg

      )

    )


    tab <- array(

      counts,

      dim = c(
        2,
        2,
        nrow(informative)
      )

    )


    # 只有一个有效分层时使用Fisher精确检验

    if (nrow(informative) == 1) {

      fit <- fisher.test(

        tab[, , 1],

        alternative = "greater"

      )

    } else {


      # 多个分层使用精确Mantel-Haenszel检验

      fit <- mantelhaen.test(

        tab,

        exact = TRUE,

        alternative = "greater"

      )

    }

  }


  # 整理统计结果

  result <- data.frame(

    target_universal_n = sum(target),

    target_matched_n = n,

    matched_strata = nrow(matched),

    informative_strata = nrow(informative),

    target_no_call_n = sum(matched$no_target),

    target_no_call_pct = 100 * target_rate,

    matched_bg_no_call_pct = 100 * bg_rate,

    excess_pp = 100 * (target_rate - bg_rate),

    odds_ratio = if (is.null(fit)) {
      NA_real_
    } else {
      unname(fit$estimate)
    },

    p = if (is.null(fit)) {
      NA_real_
    } else {
      fit$p.value
    }

  )


  return(result)

}


# ============================================================
# Part 5. HAR Universal cCREs
# ============================================================


# 23. HAR 在 C3 中不开放的比例
# ------------------------------------------------------------

HAR_C3 <- matched_test(

  breadth = universal$open_other,

  target = universal$in_HAR,

  no_call = universal$no_C3

)

HAR_C3


# 24. HAR 在 C10 中不开放的比例
# ------------------------------------------------------------

HAR_C10 <- matched_test(

  breadth = universal$open_other,

  target = universal$in_HAR,

  no_call = universal$no_C10

)

HAR_C10


# 25. HAR 在 C3 和 C10 中均不开放的比例
# ------------------------------------------------------------

HAR_C3_C10 <- matched_test(

  breadth = universal$open_other,

  target = universal$in_HAR,

  no_call = universal$no_C3_C10

)

HAR_C3_C10


# ============================================================
# Part 6. hCONDEL Universal cCREs
# ============================================================


# 26. hCONDEL 在 C3 中不开放的比例
# ------------------------------------------------------------

hCONDEL_C3 <- matched_test(

  breadth = universal$open_other,

  target = universal$in_hCONDEL,

  no_call = universal$no_C3

)

hCONDEL_C3


# 27. hCONDEL 在 C10 中不开放的比例
# ------------------------------------------------------------

hCONDEL_C10 <- matched_test(

  breadth = universal$open_other,

  target = universal$in_hCONDEL,

  no_call = universal$no_C10

)

hCONDEL_C10


# 28. hCONDEL 在 C3 和 C10 中均不开放的比例
# ------------------------------------------------------------

hCONDEL_C3_C10 <- matched_test(

  breadth = universal$open_other,

  target = universal$in_hCONDEL,

  no_call = universal$no_C3_C10

)

hCONDEL_C3_C10


# ============================================================
# Part 7. Multiple testing correction
# ============================================================


# 29. 合并六组统计结果
# ------------------------------------------------------------

universal_tests <- rbind(

  HAR_C3,

  HAR_C10,

  HAR_C3_C10,

  hCONDEL_C3,

  hCONDEL_C10,

  hCONDEL_C3_C10

)


universal_tests$element <- rep(

  c("HAR", "hCONDEL"),

  each = 3

)


universal_tests$endpoint <- rep(

  c("C3", "C10", "C3_and_C10"),

  times = 2

)


# 30. Holm 多重检验校正
# ------------------------------------------------------------

universal_tests$p_holm <- p.adjust(

  universal_tests$p,

  method = "holm"

)


# 调整列的顺序

universal_tests <- universal_tests[, c(

  "element",

  "endpoint",

  "target_universal_n",

  "target_matched_n",

  "matched_strata",

  "informative_strata",

  "target_no_call_n",

  "target_no_call_pct",

  "matched_bg_no_call_pct",

  "excess_pp",

  "odds_ratio",

  "p",

  "p_holm"

)]

universal_tests


# 31. 保存统计结果
# ------------------------------------------------------------

write.csv(

  universal_tests,

  "HAR_hCONDEL_Universal_cCREs_matched_test.csv",

  row.names = FALSE

)


# ============================================================
# Part 8. Visualization
# ============================================================


# 32. 整理绘图数据
# ------------------------------------------------------------

plot_df <- universal_tests


plot_df$element <- factor(

  plot_df$element,

  levels = c("HAR", "hCONDEL")

)


plot_df$position <- match(

  plot_df$endpoint,

  c("C3_and_C10", "C10", "C3")

)


# 33. 设置 Holm 校正后的P值标签
# ------------------------------------------------------------

plot_df$p_label <- vapply(

  plot_df$p_holm,

  function(p) {

    if (is.na(p)) return("'NA'")

    if (p == 0) return("'< 2.2e-16'")

    x <- strsplit(

      formatC(p, digits = 2, format = "e"),

      "e",

      fixed = TRUE

    )[[1]]

    sprintf(

      "%s %%*%% 10^{%d}",

      x[1],

      as.integer(x[2])

    )

  },

  character(1)

)


# 34. 准备绘图使用的两组散点
# ------------------------------------------------------------

background_df <- data.frame(

  element = plot_df$element,

  position = plot_df$position,

  pct = plot_df$matched_bg_no_call_pct,

  series = "Matched background"

)


target_df <- data.frame(

  element = plot_df$element,

  position = plot_df$position,

  pct = plot_df$target_no_call_pct,

  series = "Target cCREs"

)


point_df <- rbind(

  background_df,

  target_df

)


series_order <- c(

  "Matched background",

  "Target cCREs"

)


header_df <- data.frame(

  element = unique(plot_df$element),

  label = "Holm-adjusted P"

)


# 35. 绘制配对散点图
# ------------------------------------------------------------

p_universal <- ggplot(

  plot_df,

  aes(y = position)

) +


  geom_vline(

    xintercept = 100,

    color = "#DCE3E9",

    linewidth = 0.35

  ) +


  # 连接匹配背景和目标组

  geom_segment(

    aes(

      x = matched_bg_no_call_pct,

      xend = target_no_call_pct,

      yend = position

    ),

    color = "#B6C1CA",

    linewidth = 0.65

  ) +


  # 绘制散点

  geom_point(

    data = point_df,

    aes(

      x = pct,

      color = series,

      shape = series

    ),

    size = 2.65,

    stroke = 0.85

  ) +


  # 背景组百分比

  geom_text(

    aes(

      x = matched_bg_no_call_pct - 3.5,

      label = sprintf("%.1f%%", matched_bg_no_call_pct)

    ),

    hjust = 1,

    size = 2.65,

    color = "#52616E"

  ) +


  # 目标组百分比

  geom_text(

    aes(

      x = target_no_call_pct + 3.5,

      label = sprintf("%.1f%%", target_no_call_pct)

    ),

    hjust = 0,

    size = 2.65,

    color = "#204F78"

  ) +


  # Holm校正后的P值

  geom_text(

    aes(

      x = 104,

      label = p_label

    ),

    parse = TRUE,

    hjust = 0,

    size = 2.75,

    color = "#26333D"

  ) +


  # P值列标题

  geom_text(

    data = header_df,

    aes(

      x = 104,

      y = 3.55,

      label = label

    ),

    inherit.aes = FALSE,

    hjust = 0,

    size = 2.65,

    color = "#52616E"

  ) +


  facet_wrap(

    ~ element,

    nrow = 1

  ) +


  scale_y_continuous(

    breaks = 1:3,

    labels = c(
      "C3 and C10",
      "C10",
      "C3"
    ),

    limits = c(0.55, 3.8),

    expand = expansion(mult = 0)

  ) +


  scale_x_continuous(

    breaks = seq(0, 100, 25),

    expand = expansion(mult = 0)

  ) +


  coord_cartesian(

    xlim = c(0, 142),

    clip = "off"

  ) +


  scale_color_manual(

    values = c(

      "Matched background" = "#657683",

      "Target cCREs" = "#245984"

    ),

    breaks = series_order,

    name = NULL

  ) +


  scale_shape_manual(

    values = c(

      "Matched background" = 1,

      "Target cCREs" = 19

    ),

    breaks = series_order,

    name = NULL

  ) +


  labs(

    x = "Universal cCREs with no peak call (%)",

    y = NULL

  ) +


  theme_minimal(

    base_size = 9,

    base_family = "sans"

  ) +


  theme(

    legend.position = "top",

    legend.justification = "left",

    legend.key.width = grid::unit(4, "mm"),

    legend.margin = margin(b = 3),

    strip.text = element_text(

      size = 10,

      face = "bold",

      hjust = 0

    ),

    panel.spacing.x = grid::unit(5, "mm"),

    panel.grid.major.x = element_line(

      color = "#EDF0F3",

      linewidth = 0.35

    ),

    panel.grid.major.y = element_blank(),

    panel.grid.minor = element_blank(),

    axis.text = element_text(

      color = "#26333D"

    ),

    axis.title.x = element_text(

      margin = margin(t = 7)

    ),

    plot.margin = margin(5, 7, 5, 6)

  )

p_universal


# 36. 保存最终图片
# ------------------------------------------------------------

ggsave(

  "HAR_hCONDEL_Universal_cCREs_comparison.pdf",

  plot = p_universal,

  width = 8,

  height = 3.5,

  bg = "white"

)


ggsave(

  "HAR_hCONDEL_Universal_cCREs_comparison.png",

  plot = p_universal,

  width = 8,

  height = 3.5,

  dpi = 300,

  bg = "white"

)