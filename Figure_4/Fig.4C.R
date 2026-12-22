# ============================================================
# Fig.4C UMAP visualization of evolutionary features
# ============================================================


# 1. 清空环境变量
# ------------------------------------------------------------

rm(list = ls(all.names = TRUE))

gc()

Sys.umask("022")


# 2. 加载需要的包
# ------------------------------------------------------------

library(data.table)
library(ggplot2)
library(ggrastr)
library(RColorBrewer)
library(patchwork)
library(grid)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list5")


# 3. 设置需要绘制的18个指标
# ------------------------------------------------------------

features <- c(

  "Num_of_mammals_above_0.0_aligned",
  "Num_of_mammals_above_0.9_aligned",

  "Num_of_primate_above_0.0_aligned",
  "Num_of_primate_above_0.9_aligned",

  "Num_of_great_apes_above_0.0_aligned",
  "Num_of_great_apes_above_0.9_aligned",

  "Num_of_small_apes_above_0.0_aligned",
  "Num_of_small_apes_above_0.9_aligned",

  "Num_of_old_world_monkeys_above_0.0_aligned",
  "Num_of_old_world_monkeys_above_0.9_aligned",

  "Num_of_new_world_monkeys_above_0.0_aligned",
  "Num_of_new_world_monkeys_above_0.9_aligned",

  "Num_of_tarsiers_above_0.0_aligned",
  "Num_of_tarsiers_above_0.9_aligned",

  "Num_of_lemuriforms_apes_above_0.0_aligned",
  "Num_of_lemuriforms_apes_above_0.9_aligned",

  "Num_of_human_specific_above_0.0_aligned",
  "Num_of_human_specific_above_0.9_aligned"

)


# 4. 读取 peak 注释信息
# ------------------------------------------------------------

peak_meta <- fread(

  "../Files/HE_Peak_anno_meta.csv",

  select = c(

    "Fig4C_UMAP_1",
    "Fig4C_UMAP_2",
    "Fig4C_show",

    "Fig4B_Evolution clade",

    "Evolutionary_distance",

    "TE_overlap",

    "phastCons100way",

    "ArchR_peakType",

    "Gini_score",

    features

  ),

  data.table = FALSE

)

dim(peak_meta)

head(peak_meta)

colnames(peak_meta)


# 5. 筛选 Fig4C_show 为 TRUE 的 peaks
# ------------------------------------------------------------

table(peak_meta$Fig4C_show)

df <- peak_meta[

  as.logical(peak_meta$Fig4C_show) %in% TRUE,

]

dim(df)

# 1014649 peaks


# 简化 UMAP 坐标列名

colnames(df)[colnames(df) == "Fig4C_UMAP_1"] <- "UMAP_1"

colnames(df)[colnames(df) == "Fig4C_UMAP_2"] <- "UMAP_2"

colnames(df)[colnames(df) == "Fig4B_Evolution clade"] <- "clade"


head(df)

range(df$UMAP_1)

range(df$UMAP_2)

stopifnot(

  all(is.finite(df$UMAP_1)),

  all(is.finite(df$UMAP_2))

)


# 释放原始数据占用的内存

rm(peak_meta)

gc()


# 6. 随机打乱 peak 的绘制顺序
# ------------------------------------------------------------

# 保留全部 peaks，避免原始行顺序影响颜色覆盖
# 所有 UMAP 使用相同的绘制顺序

set.seed(447)

df <- df[sample.int(nrow(df)), ]

rownames(df) <- NULL


# 7. 设置所有 UMAP 共用的坐标范围
# ------------------------------------------------------------

x_range <- range(df$UMAP_1)

y_range <- range(df$UMAP_2)


# 在四周保留少量空白

x_lim <- x_range + c(-1, 1) * diff(x_range) * 0.05

y_lim <- y_range + c(-1, 1) * diff(y_range) * 0.05


# 8. 设置 UMAP 绘图参数
# ------------------------------------------------------------

point_size <- 0.18

point_alpha <- 0.15

raster_dpi <- 400


# 连续变量颜色
# 沿用之前447 UMAP的蓝色、白色、红色渐变

continuous_colors <- rev(
  brewer.pal(11, "RdBu")
)[1:10]


# 9. 设置统一的 UMAP 主题
# ------------------------------------------------------------

umap_theme <- theme_void() +

  theme(

    aspect.ratio = 1,

    panel.background = element_rect(
      fill = "white",
      color = NA
    ),

    panel.border = element_rect(
      fill = NA,
      color = "black",
      linewidth = 0.65
    ),

    plot.background = element_rect(
      fill = "white",
      color = NA
    ),

    plot.title = element_text(
      size = 13,
      color = "black",
      hjust = 0.5,
      margin = margin(b = 5)
    ),

    legend.position = "bottom",

    legend.direction = "horizontal",

    legend.title.position = "top",

    legend.title = element_text(
      size = 10,
      hjust = 0.5
    ),

    legend.text = element_text(
      size = 9,
      color = "black"
    ),

    legend.key = element_blank(),

    legend.key.height = unit(4, "mm"),

    legend.key.width = unit(4, "mm"),

    legend.spacing.x = unit(1, "mm"),

    legend.box.spacing = unit(2, "mm"),

    legend.margin = margin(0, 0, 0, 0),

    plot.margin = margin(5, 5, 5, 5)

  )


# ============================================================
# Part 1. Continuous UMAP features
# ============================================================


# 10. 定义连续变量 UMAP 绘图函数
# ------------------------------------------------------------

plot_continuous <- function(feature,
                            title,
                            color_limits,
                            legend_title = NULL) {

  plot_df <- data.frame(

    x = df$UMAP_1,

    y = df$UMAP_2,

    value = df[[feature]]

  )


  p <- ggplot(
    plot_df,
    aes(x = x, y = y, color = value)
  ) +

    geom_point_rast(

      size = point_size,

      alpha = point_alpha,

      shape = 16,

      stroke = 0,

      raster.dpi = raster_dpi,

      dev = "ragg"

    ) +

    scale_color_gradientn(

      colors = continuous_colors,

      limits = color_limits,

      breaks = color_limits,

      oob = scales::squish,

      na.value = "#BDBDBD",

      name = legend_title,

      guide = guide_colorbar(

        direction = "horizontal",

        barwidth = unit(32, "mm"),

        barheight = unit(3.5, "mm"),

        frame.colour = "black",

        frame.linewidth = 0.3,

        ticks = FALSE

      )

    ) +

    coord_cartesian(

      xlim = x_lim,

      ylim = y_lim,

      expand = FALSE

    ) +

    labs(title = title) +

    umap_theme


  return(p)

}


# 11. 先画一张 All mammals 的 UMAP 查看效果
# ------------------------------------------------------------

p_mammals <- plot_continuous(

  feature = "Num_of_mammals_above_0.9_aligned",

  title = "All mammals",

  color_limits = c(1, 447),

  legend_title = "# Mammals"

)

p_mammals


# 12. 设置不同物种类群的绘图信息
# ------------------------------------------------------------

# 两个阈值使用相同的颜色范围
# 范围根据 Fig4C_show 为 TRUE 的数据确定

species_info <- data.frame(

  Group = c(

    "mammals",

    "primate",

    "great_apes",

    "small_apes",

    "old_world_monkeys",

    "new_world_monkeys",

    "tarsiers",

    "lemuriforms_apes"

  ),

  Title = c(

    "All mammals",

    "All primates",

    "Great apes",

    "Small apes",

    "Old World monkeys",

    "New World monkeys",

    "Tarsiers",

    "Lemuriforms"

  ),

  Legend = c(

    "# Mammals",

    "# Primates",

    "# Great apes",

    "# Small apes",

    "# Old World monkeys",

    "# New World monkeys",

    "# Tarsiers",

    "# Lemuriforms"

  ),

  Min = c(

    1,

    1,

    1,

    0,

    0,

    0,

    0,

    0

  ),

  Max = c(

    447,

    243,

    7,

    13,

    85,

    83,

    4,

    51

  )

)

species_info


# 13. 批量绘制 alignment threshold 0.0 的 UMAP
# ------------------------------------------------------------

plot_0 <- list()


for (i in seq_len(nrow(species_info))) {

  group <- species_info$Group[i]


  feature <- paste0(

    "Num_of_",

    group,

    "_above_0.0_aligned"

  )


  plot_0[[group]] <- plot_continuous(

    feature = feature,

    title = paste0(
      species_info$Title[i],
      " (0.0)"
    ),

    color_limits = c(

      species_info$Min[i],

      species_info$Max[i]

    ),

    legend_title = species_info$Legend[i]

  )

}


# 单独查看各张 UMAP

plot_0[["mammals"]]

plot_0[["primate"]]

plot_0[["great_apes"]]

plot_0[["small_apes"]]

plot_0[["old_world_monkeys"]]

plot_0[["new_world_monkeys"]]

plot_0[["tarsiers"]]

plot_0[["lemuriforms_apes"]]


# 14. 批量绘制 alignment threshold 0.9 的 UMAP
# ------------------------------------------------------------

plot_90 <- list()


for (i in seq_len(nrow(species_info))) {

  group <- species_info$Group[i]


  feature <- paste0(

    "Num_of_",

    group,

    "_above_0.9_aligned"

  )


  plot_90[[group]] <- plot_continuous(

    feature = feature,

    title = paste0(
      species_info$Title[i],
      " (0.9)"
    ),

    color_limits = c(

      species_info$Min[i],

      species_info$Max[i]

    ),

    legend_title = species_info$Legend[i]

  )

}


# 单独查看各张 UMAP

plot_90[["mammals"]]

plot_90[["primate"]]

plot_90[["great_apes"]]

plot_90[["small_apes"]]

plot_90[["old_world_monkeys"]]

plot_90[["new_world_monkeys"]]

plot_90[["tarsiers"]]

plot_90[["lemuriforms_apes"]]


# ============================================================
# Part 2. Categorical UMAP features
# ============================================================


# 15. 定义分类变量 UMAP 绘图函数
# ------------------------------------------------------------

plot_category <- function(feature,
                          title,
                          colors,
                          legend_labels = names(colors),
                          legend_nrow = 1) {


  plot_df <- data.frame(

    x = df$UMAP_1,

    y = df$UMAP_2,

    value = factor(

      df[[feature]],

      levels = names(colors)

    )

  )


  p <- ggplot(

    plot_df,

    aes(x = x, y = y, color = value)

  ) +

    geom_point_rast(

      size = point_size,

      alpha = point_alpha,

      shape = 16,

      stroke = 0,

      raster.dpi = raster_dpi,

      dev = "ragg"

    ) +

    scale_color_manual(

      values = colors,

      breaks = names(colors),

      labels = legend_labels,

      na.value = "#BDBDBD",

      name = NULL,

      drop = FALSE,

      guide = guide_legend(

        nrow = legend_nrow,

        byrow = TRUE,

        override.aes = list(

          size = 3,

          alpha = 1

        )

      )

    ) +

    coord_cartesian(

      xlim = x_lim,

      ylim = y_lim,

      expand = FALSE

    ) +

    labs(title = title) +

    umap_theme


  return(p)

}


# 16. Human-specific alignment threshold 0.0
# ------------------------------------------------------------

table(df$Num_of_human_specific_above_0.0_aligned)


human_colors <- c(

  "Human-specific" = "#E63946",

  "Non-human-specific" = "#D3D3D3"

)


p_human_0 <- plot_category(

  feature = "Num_of_human_specific_above_0.0_aligned",

  title = "Human-specific (0.0)",

  colors = human_colors

)

p_human_0


# 17. Human-specific alignment threshold 0.9
# ------------------------------------------------------------

table(df$Num_of_human_specific_above_0.9_aligned)


p_human_90 <- plot_category(

  feature = "Num_of_human_specific_above_0.9_aligned",

  title = "Human-specific (0.9)",

  colors = human_colors

)

p_human_90


# 将两张 Human-specific UMAP 加入对应的 list

plot_0[["human_specific"]] <- p_human_0

plot_90[["human_specific"]] <- p_human_90


# ============================================================
# Part 3. Evolution clade UMAP
# ============================================================


# 18. 查看进化分类信息
# ------------------------------------------------------------

table(df$clade)


# 19. 合并进化分类
# ------------------------------------------------------------

# 参考之前447.R的三角热图编号
#
# 1             Highly_conserved
# 2,4,7,11      Evolving
# 3             Primate_specific
# 6             Anthropoid_specific
# 10            Catarrhine_specific
# 14            Apes_specific
# Other         其他类型


df$Evolution_clade <- "Other"


# Highly conserved

df$Evolution_clade[

  df$clade == "Highly_conserved"

] <- "Highly_conserved"


# Evolving

df$Evolution_clade[

  df$clade %in% c(

    "Primate_evolving",

    "Anthropoid_evolving",

    "Catarrhine_evolving",

    "Apes_evolving"

  )

] <- "Evolving"


# Primate specific

df$Evolution_clade[

  df$clade == "Primate_specific"

] <- "Primate_specific"


# Anthropoid specific

df$Evolution_clade[

  df$clade == "Anthropoid_specific"

] <- "Anthropoid_specific"


# Catarrhine specific

df$Evolution_clade[

  df$clade == "Catarrhine_specific"

] <- "Catarrhine_specific"


# Apes specific

df$Evolution_clade[

  df$clade == "Apes_specific"

] <- "Apes_specific"


table(df$Evolution_clade)


# 20. 设置 Evolution clade 颜色
# ------------------------------------------------------------

clade_colors <- c(

  "Highly_conserved" = "#3054A3",

  "Evolving" = "#17A6B5",

  "Primate_specific" = "#800080",

  "Anthropoid_specific" = "#72BB65",

  "Catarrhine_specific" = "#F2A444",

  "Apes_specific" = "#D94F54",

  "Other" = "#D3D3D3"

)


# 与三角热图对应的编号

clade_labels <- c(

  "1",

  "2, 4, 7, 11",

  "3",

  "6",

  "10",

  "14",

  "Other"

)


# 21. 绘制 Evolution clade UMAP
# ------------------------------------------------------------

p_clade <- plot_category(

  feature = "Evolution_clade",

  title = "Evolution clade",

  colors = clade_colors,

  legend_labels = clade_labels,

  legend_nrow = 2

)

p_clade


# 22. 绘制带有完整分类名称的版本
# ------------------------------------------------------------

p_clade_full <- plot_category(

  feature = "Evolution_clade",

  title = "Evolution clade",

  colors = clade_colors,

  legend_labels = c(

    "Highly conserved",

    "Evolving",

    "Primate specific",

    "Anthropoid specific",

    "Catarrhine specific",

    "Apes specific",

    "Other"

  ),

  legend_nrow = 4

)

p_clade_full


# ============================================================
# Part 4. Evolutionary distance and TE overlap
# ============================================================


# 23. Evolutionary distance UMAP
# ------------------------------------------------------------

summary(df$Evolutionary_distance)


p_evo <- plot_continuous(

  feature = "Evolutionary_distance",

  title = "Evo-distance",

  color_limits = c(0, 1),

  legend_title = "Evo-distance"

)

p_evo


# 24. TE overlap UMAP
# ------------------------------------------------------------

table(df$TE_overlap)


te_colors <- c(

  "TE_element" = "#64BA9F",

  "other" = "#D3D3D3"

)


p_TE <- plot_category(

  feature = "TE_overlap",

  title = "Overlap TE",

  colors = te_colors,

  legend_labels = c(

    "TE cCREs",

    "Other cCREs"

  )

)

p_TE


# ============================================================
# Part 5. Conservation and genomic annotation
# ============================================================


# 25. phastCons100way UMAP
# ------------------------------------------------------------

summary(df$phastCons100way)

sum(is.na(df$phastCons100way))


# 缺失值使用灰色显示

p_phastCons <- plot_continuous(

  feature = "phastCons100way",

  title = "phastCons100way",

  color_limits = c(0, 1)

)

p_phastCons


# 26. cCRE types UMAP
# ------------------------------------------------------------

table(df$ArchR_peakType)


peaktype_colors <- c(

  "Distal" = "#F8766D",

  "Intronic" = "#00BFC4",

  "Exonic" = "#7CAE00",

  "Promoter" = "#A67DB8"

)


p_peaktype <- plot_category(

  feature = "ArchR_peakType",

  title = "cCRE types",

  colors = peaktype_colors,

  legend_nrow = 2

)

p_peaktype


# 27. Promoter position UMAP
# ------------------------------------------------------------

df$Promoter_position <- ifelse(

  df$ArchR_peakType == "Promoter",

  "Promoter",

  "Other"

)

table(df$Promoter_position)


promoter_colors <- c(

  "Other" = "#D3D3D3",

  "Promoter" = "#00BFC4"

)


p_promoter <- plot_category(

  feature = "Promoter_position",

  title = "Promoter position",

  colors = promoter_colors

)

p_promoter


# 28. Gini score UMAP
# ------------------------------------------------------------

summary(df$Gini_score)


p_gini <- plot_continuous(

  feature = "Gini_score",

  title = "Gini score",

  color_limits = c(0, 1)

)

p_gini


# ============================================================
# Part 6. Save individual UMAPs
# ============================================================


# 29. 创建图片保存目录
# ------------------------------------------------------------

dir.create(

  "Fig4C_UMAP",

  showWarnings = FALSE

)

dir.create(

  "Fig4C_UMAP/Individual",

  showWarnings = FALSE

)

dir.create(

  "Fig4C_UMAP/Combined",

  showWarnings = FALSE

)


# 30. 定义图片保存函数
# ------------------------------------------------------------

save_umap <- function(p, filename,
                      width = 4.5,
                      height = 5.3) {


  # PDF

  ggsave(

    filename = paste0(filename, ".pdf"),

    plot = p,

    device = grDevices::cairo_pdf,

    width = width,

    height = height,

    units = "in",

    bg = "white"

  )


  # PNG

  ggsave(

    filename = paste0(filename, ".png"),

    plot = p,

    device = ragg::agg_png,

    width = width,

    height = height,

    units = "in",

    dpi = 400,

    bg = "white"

  )

}


# 31. 保存18个物种比对相关指标
# ------------------------------------------------------------

for (i in names(plot_0)) {


  save_umap(

    plot_0[[i]],

    paste0(

      "Fig4C_UMAP/Individual/Num_of_",

      i,

      "_above_0.0_aligned"

    )

  )


  save_umap(

    plot_90[[i]],

    paste0(

      "Fig4C_UMAP/Individual/Num_of_",

      i,

      "_above_0.9_aligned"

    )

  )

}


# 32. 保存其他注释指标
# ------------------------------------------------------------

annotation_plots <- list(

  Evolution_clade = p_clade,

  Evolution_clade_full = p_clade_full,

  Evolutionary_distance = p_evo,

  TE_overlap = p_TE,

  phastCons100way = p_phastCons,

  cCRE_types = p_peaktype,

  Promoter_position = p_promoter,

  Gini_score = p_gini

)


for (i in names(annotation_plots)) {

  save_umap(

    annotation_plots[[i]],

    paste0(

      "Fig4C_UMAP/Individual/",

      i

    )

  )

}


# ============================================================
# Part 7. Combined UMAP figures
# ============================================================


# 33. 将 alignment threshold 0.0 的9张UMAP拼在一起
# ------------------------------------------------------------

p_all_0 <- wrap_plots(

  plot_0,

  ncol = 3,

  nrow = 3

)

p_all_0


save_umap(

  p_all_0,

  "Fig4C_UMAP/Combined/Alignment_threshold_0.0",

  width = 13.5,

  height = 15.9

)


# 34. 将 alignment threshold 0.9 的9张UMAP拼在一起
# ------------------------------------------------------------

p_all_90 <- wrap_plots(

  plot_90,

  ncol = 3,

  nrow = 3

)

p_all_90


save_umap(

  p_all_90,

  "Fig4C_UMAP/Combined/Alignment_threshold_0.9",

  width = 13.5,

  height = 15.9

)


# 35. 将同一类群的两个阈值进行并排比较
# ------------------------------------------------------------

comparison_plots <- list()


for (i in names(plot_0)) {

  comparison_plots[[i]] <- (

    plot_0[[i]] | plot_90[[i]]

  )

}


# 单独查看

comparison_plots[["mammals"]]

comparison_plots[["primate"]]

comparison_plots[["great_apes"]]


# 保存9组比较图

for (i in names(comparison_plots)) {

  save_umap(

    comparison_plots[[i]],

    paste0(

      "Fig4C_UMAP/Combined/",

      i,

      "_0.0_vs_0.9"

    ),

    width = 9,

    height = 5.3

  )

}


# ============================================================
# Part 8. Reproduce Fig.4C
# ============================================================


# 36. 参考第一张图片进行拼图
# ------------------------------------------------------------

# 第一行
# Evolution clade | All mammals | All primates
#
# 第二行
# 空白             | Evo-distance | Overlap TE


# 使用 alignment threshold 0.9

p_mammals_90 <- plot_90[["mammals"]] +

  labs(title = "All mammals")


p_primate_90 <- plot_90[["primate"]] +

  labs(title = "All primates")


p_Fig4C_90 <- wrap_plots(

  p_clade,

  p_mammals_90,

  p_primate_90,

  plot_spacer(),

  p_evo,

  p_TE,

  ncol = 3,

  nrow = 2

)

p_Fig4C_90


save_umap(

  p_Fig4C_90,

  "Fig4C_UMAP/Combined/Fig4C_0.9",

  width = 13.5,

  height = 10.6

)


# 37. 使用 alignment threshold 0.0 绘制相同布局
# ------------------------------------------------------------

p_mammals_0 <- plot_0[["mammals"]] +

  labs(title = "All mammals")


p_primate_0 <- plot_0[["primate"]] +

  labs(title = "All primates")


p_Fig4C_0 <- wrap_plots(

  p_clade,

  p_mammals_0,

  p_primate_0,

  plot_spacer(),

  p_evo,

  p_TE,

  ncol = 3,

  nrow = 2

)

p_Fig4C_0


save_umap(

  p_Fig4C_0,

  "Fig4C_UMAP/Combined/Fig4C_0.0",

  width = 13.5,

  height = 10.6

)


# ============================================================
# Part 9. Reproduce supplementary UMAP figure
# ============================================================


# 38. 参考第二张图片绘制4个并排的UMAP
# ------------------------------------------------------------

# phastCons100way
# cCRE types
# Promoter position
# Gini score


p_supplementary <- wrap_plots(

  p_phastCons,

  p_peaktype,

  p_promoter,

  p_gini,

  ncol = 4,

  nrow = 1

)

p_supplementary


save_umap(

  p_supplementary,

  "Fig4C_UMAP/Combined/Supplementary_UMAP",

  width = 18,

  height = 5.3

)