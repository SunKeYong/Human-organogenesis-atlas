# ============================================================
# Fig.4F
# Evolutionary distance and number of aligned species
# across 131 human cell subtypes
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
library(patchwork)
library(grid)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list6")


# 3. 读取 peak 进化注释信息
# ------------------------------------------------------------

peak_meta <- fread(

  "../Files/HE_Peak_anno_meta.csv",

  select = c(

    "chr",

    "start",

    "end",

    "Evolutionary_distance",

    "Num_of_mammals_above_0.9_aligned"

  ),

  data.table = FALSE

)


# 简化列名

colnames(peak_meta) <- c(

  "chr",

  "start",

  "end",

  "Evo_distance",

  "Species_number"

)


# 构建 peak ID

peak_meta$Peaks <- paste0(

  peak_meta$chr, ":",

  peak_meta$start, "-",

  peak_meta$end

)

head(peak_meta)

dim(peak_meta)

summary(peak_meta$Evo_distance)

summary(peak_meta$Species_number)


# 4. 读取不同细胞类型的 peak call 信息
# ------------------------------------------------------------

peak_call <- fread(

  "../Files/HE_peaks_by_celltypes.csv",

  drop = 1,

  data.table = FALSE

)

dim(peak_call)

peak_call[1:5, 1:10]


# 5. 根据 peak ID 匹配两张表
# ------------------------------------------------------------

idx <- match(

  peak_meta$Peaks,

  peak_call$Peaks

)

sum(is.na(idx))

# 0

stopifnot(!anyNA(idx))


# 6. 提取131个细胞亚型
# ------------------------------------------------------------

subtype <- grep(

  "^C[0-9]+\\.[0-9]+$",

  colnames(peak_call),

  value = TRUE

)

length(subtype)

head(subtype)

# 131


# 提取细胞大类

major <- sub("\\..*$", "", subtype)

table(major)


# 7. 设置细胞大类的排列顺序
# ------------------------------------------------------------

major_order <- paste0("C", 1:11)

major_order


# 提取亚型编号

subtype_num <- as.integer(

  sub("^.*\\.", "", subtype)

)


# 按照 C1-C11 和亚型编号排序

col_order <- order(

  match(major, major_order),

  subtype_num

)

subtype <- subtype[col_order]

major <- major[col_order]

subtype

table(major)


# ============================================================
# Part 1. Calculate evolutionary features for each cell subtype
# ============================================================


# 8. 创建保存统计结果的数据框
# ------------------------------------------------------------

celltype_df <- data.frame(

  Subtype = subtype,

  Major = major,

  Peak_number = NA_integer_,

  Evo_distance_mean = NA_real_,

  Evo_distance_median = NA_real_,

  Species_number_mean = NA_real_,

  Species_number_median = NA_real_

)

head(celltype_df)


# 9. 计算每个细胞亚型的进化距离和物种比对数量
# ------------------------------------------------------------

for (i in seq_along(subtype)) {


  # 当前细胞亚型

  cell <- subtype[i]


  # 提取该亚型检出的 peaks

  peak_index <- as.logical(

    peak_call[[cell]][idx]

  )

  stopifnot(!anyNA(peak_index))


  # 提取对应 peaks 的进化距离

  evo <- peak_meta$Evo_distance[peak_index]


  # 提取对应 peaks 的比对物种数量

  species <- peak_meta$Species_number[peak_index]


  # 统计 peak 数量

  celltype_df$Peak_number[i] <- sum(peak_index)


  # 计算进化距离的平均值

  celltype_df$Evo_distance_mean[i] <- mean(

    evo,

    na.rm = TRUE

  )


  # 计算进化距离的中位数

  celltype_df$Evo_distance_median[i] <- median(

    evo,

    na.rm = TRUE

  )


  # 计算比对物种数量的平均值

  celltype_df$Species_number_mean[i] <- mean(

    species,

    na.rm = TRUE

  )


  # 计算比对物种数量的中位数

  celltype_df$Species_number_median[i] <- median(

    species,

    na.rm = TRUE

  )

}


# 10. 查看统计结果
# ------------------------------------------------------------

head(celltype_df)

dim(celltype_df)

summary(celltype_df$Evo_distance_mean)

summary(celltype_df$Species_number_mean)


# 查看 C5 Hepatocytes 的结果

subset(

  celltype_df,

  Major == "C5"

)


# 设置大类排列顺序

celltype_df$Major <- factor(

  celltype_df$Major,

  levels = major_order

)

table(celltype_df$Major)


# 11. 保存131个细胞亚型的统计结果
# ------------------------------------------------------------

write.csv(

  celltype_df,

  "Fig4F_131_celltypes_evolutionary_features.csv",

  row.names = FALSE

)


# 释放大矩阵占用的内存

rm(peak_call, peak_meta)

gc()


# ============================================================
# Part 2. Set colors and cell type labels
# ============================================================


# 12. 设置11个细胞大类的颜色
# ------------------------------------------------------------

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


# 13. 设置11个细胞大类的名称
# ------------------------------------------------------------

major_labels <- c(

  C1  = "C1: CNS neurons",

  C2  = "C2: Epithelial cells",

  C3  = "C3: Erythroid cells",

  C4  = "C4: Retinal cells",

  C5  = "C5: Hepatocytes",

  C6  = "C6: Mesoderm",

  C7  = "C7: Muscle cells",

  C8  = "C8: Neuroectoderm and glia",

  C9  = "C9: PNS",

  C10 = "C10: White blood cells",

  C11 = "C11: Endothelial cells"

)


# 14. 设置统一的绘图主题
# ------------------------------------------------------------

box_theme <- theme_classic(base_size = 12) +

  theme(

    axis.line = element_line(

      color = "black",

      linewidth = 0.55

    ),

    axis.ticks = element_line(

      color = "black",

      linewidth = 0.5

    ),

    axis.ticks.length = unit(2, "mm"),

    axis.text.x = element_text(

      color = "black",

      size = 12

    ),

    axis.text.y = element_text(

      color = "black",

      size = 12

    ),

    axis.title.y = element_text(

      color = "black",

      size = 12,

      margin = margin(r = 8)

    ),

    axis.title.x = element_blank(),

    legend.position = "bottom",

    legend.direction = "horizontal",

    legend.title.position = "left",

    legend.title = element_text(

      size = 11,

      angle = 90,

      hjust = 0.5,

      vjust = 0.5

    ),

    legend.text = element_text(

      size = 10,

      color = "black"

    ),

    legend.key = element_blank(),

    legend.key.height = unit(4.8, "mm"),

    legend.key.width = unit(5, "mm"),

    legend.spacing.x = unit(2, "mm"),

    legend.box.spacing = unit(3, "mm"),

    plot.margin = margin(10, 12, 10, 10),

    plot.background = element_rect(

      fill = "white",

      color = NA

    )

  )


# ============================================================
# Part 3. Evolutionary distance boxplot
# ============================================================


# 15. 绘制不同细胞大类的进化距离箱线图
# ------------------------------------------------------------

p_evo <- ggplot(

  celltype_df,

  aes(

    x = Major,

    y = Evo_distance_mean,

    fill = Major

  )

) +


  # 箱线图

  geom_boxplot(

    width = 0.75,

    linewidth = 0.5,

    color = "#303030",

    outlier.shape = NA,

    show.legend = FALSE

  ) +


  # 每个黑点代表一个细胞亚型

  geom_point(

    position = position_jitter(

      width = 0.15,

      height = 0,

      seed = 447

    ),

    shape = 16,

    color = "black",

    size = 1.5,

    alpha = 0.75

  ) +


  # 设置大类颜色

  scale_fill_manual(

    values = major_colors,

    breaks = major_order,

    labels = major_labels,

    name = "11 major\nclasses"

  ) +


  # 设置纵坐标

  scale_y_continuous(

    breaks = c(

      0.25,

      0.30,

      0.35,

      0.40

    ),

    labels = scales::label_number(

      accuracy = 0.01

    ),

    expand = expansion(mult = c(0.08, 0.10))

  ) +


  # 设置纵坐标标题

  labs(

    x = NULL,

    y = "Mean evolutionary distance\nof cCREs in each cell type"

  ) +


  # 设置圆形图例

  guides(

    fill = guide_legend(

      ncol = 2,

      byrow = FALSE,

      override.aes = list(

        shape = 21,

        size = 4.5,

        color = "black",

        stroke = 0.4,

        alpha = 1

      )

    )

  ) +


  box_theme +


  # 参考第一张图片隐藏横坐标文字

  theme(

    axis.text.x = element_blank()

  )


p_evo


# 16. 保存进化距离箱线图
# ------------------------------------------------------------

ggsave(

  "Fig4F_Evolutionary_distance.pdf",

  plot = p_evo,

  width = 7,

  height = 6,

  bg = "white"

)


ggsave(

  "Fig4F_Evolutionary_distance.png",

  plot = p_evo,

  width = 7,

  height = 6,

  dpi = 600,

  bg = "white"

)


# ============================================================
# Part 4. Number of aligned species boxplot
# ============================================================


# 17. 绘制不同细胞大类的比对物种数量箱线图
# ------------------------------------------------------------

p_species <- ggplot(

  celltype_df,

  aes(

    x = Major,

    y = Species_number_mean,

    fill = Major

  )

) +


  # 箱线图

  geom_boxplot(

    width = 0.75,

    linewidth = 0.5,

    color = "#303030",

    outlier.shape = NA,

    show.legend = FALSE

  ) +


  # 每个黑点代表一个细胞亚型

  geom_point(

    position = position_jitter(

      width = 0.15,

      height = 0,

      seed = 447

    ),

    shape = 16,

    color = "black",

    size = 1.5,

    alpha = 0.75

  ) +


  # 设置细胞大类颜色

  scale_fill_manual(

    values = major_colors,

    breaks = major_order,

    labels = major_labels,

    name = "11 major\nclasses"

  ) +


  # 设置纵坐标

  scale_y_continuous(

    breaks = c(

      220,

      240,

      260,

      280

    ),

    expand = expansion(mult = c(0.05, 0.06))

  ) +


  # 设置纵坐标标题

  labs(

    x = NULL,

    y = paste0(

      "Mean number of species aligned\n",

      "per cCRE in each cell type\n",

      "(Alignment >= 90% of bases)"

    )

  ) +


  # 设置圆形图例

  guides(

    fill = guide_legend(

      ncol = 3,

      byrow = FALSE,

      override.aes = list(

        shape = 21,

        size = 4.5,

        color = "black",

        stroke = 0.4,

        alpha = 1

      )

    )

  ) +


  box_theme


p_species


# 18. 保存比对物种数量箱线图
# ------------------------------------------------------------

ggsave(

  "Fig4F_Aligned_species_number.pdf",

  plot = p_species,

  width = 8,

  height = 5.5,

  bg = "white"

)


ggsave(

  "Fig4F_Aligned_species_number.png",

  plot = p_species,

  width = 8,

  height = 5.5,

  dpi = 600,

  bg = "white"

)


# ============================================================
# Part 5. Combine two boxplots
# ============================================================


# 19. 将两张箱线图并排排列
# ------------------------------------------------------------

# 两张图均显示 C1-C11 标注
# 使用同一个图例

p_evo2 <- p_evo +

  theme(

    axis.text.x = element_text(

      color = "black",

      size = 12

    ),

    legend.position = "none"

  )


p_species2 <- p_species +

  theme(

    legend.position = "none"

  )


p_combined <- p_evo2 | p_species2

p_combined


# 20. 保存组合图
# ------------------------------------------------------------

ggsave(

  "Fig4F_Evolutionary_distance_and_species_number.pdf",

  plot = p_combined,

  width = 12,

  height = 4.5,

  bg = "white"

)


ggsave(

  "Fig4F_Evolutionary_distance_and_species_number.png",

  plot = p_combined,

  width = 12,

  height = 4.5,

  dpi = 600,

  bg = "white"

)







# ============================================================
# Part 6. Median evolutionary distance
# ============================================================


# 21. 查看之前计算的中位数
# ------------------------------------------------------------

head(celltype_df)

summary(celltype_df$Evo_distance_median)

summary(celltype_df$Species_number_median)


# 查看 C5 的平均值和中位数

subset(celltype_df, Major == "C5")


# 22. 绘制不同细胞大类的进化距离中位数箱线图
# ------------------------------------------------------------

p_evo_median <- ggplot(

  celltype_df,

  aes(

    x = Major,

    y = Evo_distance_median,

    fill = Major

  )

) +


  geom_boxplot(

    width = 0.75,

    linewidth = 0.5,

    color = "#303030",

    outlier.shape = NA,

    show.legend = FALSE

  ) +


  geom_point(

    position = position_jitter(

      width = 0.15,

      height = 0,

      seed = 447

    ),

    shape = 16,

    color = "black",

    size = 1.5,

    alpha = 0.75

  ) +


  scale_fill_manual(

    values = major_colors,

    breaks = major_order,

    labels = major_labels,

    name = "11 major\nclasses"

  ) +


  scale_y_continuous(

    breaks = scales::breaks_pretty(n = 5),

    labels = scales::label_number(

      accuracy = 0.01

    ),

    expand = expansion(mult = c(0.08, 0.10))

  ) +


  labs(

    x = NULL,

    y = "Median evolutionary distance\nof cCREs in each cell type"

  ) +


  guides(

    fill = guide_legend(

      ncol = 2,

      byrow = FALSE,

      override.aes = list(

        shape = 21,

        size = 4.5,

        color = "black",

        stroke = 0.4,

        alpha = 1

      )

    )

  ) +


  box_theme +

  theme(

    axis.text.x = element_blank()

  )


p_evo_median


# 23. 保存进化距离中位数箱线图
# ------------------------------------------------------------

ggsave(

  "Fig4F_Evolutionary_distance_median.pdf",

  plot = p_evo_median,

  width = 7,

  height = 6,

  bg = "white"

)


ggsave(

  "Fig4F_Evolutionary_distance_median.png",

  plot = p_evo_median,

  width = 7,

  height = 6,

  dpi = 600,

  bg = "white"

)


# ============================================================
# Part 7. Median number of aligned species
# ============================================================


# 24. 绘制不同细胞大类的比对物种数量中位数箱线图
# ------------------------------------------------------------

p_species_median <- ggplot(

  celltype_df,

  aes(

    x = Major,

    y = Species_number_median,

    fill = Major

  )

) +


  geom_boxplot(

    width = 0.75,

    linewidth = 0.5,

    color = "#303030",

    outlier.shape = NA,

    show.legend = FALSE

  ) +


  geom_point(

    position = position_jitter(

      width = 0.15,

      height = 0,

      seed = 447

    ),

    shape = 16,

    color = "black",

    size = 1.5,

    alpha = 0.75

  ) +


  scale_fill_manual(

    values = major_colors,

    breaks = major_order,

    labels = major_labels,

    name = "11 major\nclasses"

  ) +


  scale_y_continuous(

    breaks = scales::breaks_pretty(n = 5),

    expand = expansion(mult = c(0.05, 0.06))

  ) +


  labs(

    x = NULL,

    y = paste0(

      "Median number of species aligned\n",

      "per cCRE in each cell type\n",

      "(Alignment >= 90% of bases)"

    )

  ) +


  guides(

    fill = guide_legend(

      ncol = 3,

      byrow = FALSE,

      override.aes = list(

        shape = 21,

        size = 4.5,

        color = "black",

        stroke = 0.4,

        alpha = 1

      )

    )

  ) +


  box_theme


p_species_median


# 25. 保存比对物种数量中位数箱线图
# ------------------------------------------------------------

ggsave(

  "Fig4F_Aligned_species_number_median.pdf",

  plot = p_species_median,

  width = 8,

  height = 5.5,

  bg = "white"

)


ggsave(

  "Fig4F_Aligned_species_number_median.png",

  plot = p_species_median,

  width = 8,

  height = 5.5,

  dpi = 600,

  bg = "white"

)


# ============================================================
# Part 8. Combine two median boxplots
# ============================================================


# 26. 将两张中位数箱线图并排排列
# ------------------------------------------------------------

p_evo_median2 <- p_evo_median +

  theme(

    axis.text.x = element_text(

      color = "black",

      size = 12

    ),

    legend.position = "none"

  )


p_species_median2 <- p_species_median +

  theme(

    legend.position = "none"

  )


p_combined_median <- p_evo_median2 | p_species_median2

p_combined_median


# 27. 保存中位数组合图
# ------------------------------------------------------------

ggsave(

  "Fig4F_Evolutionary_distance_and_species_number_median.pdf",

  plot = p_combined_median,

  width = 12,

  height = 4.5,

  bg = "white"

)


ggsave(

  "Fig4F_Evolutionary_distance_and_species_number_median.png",

  plot = p_combined_median,

  width = 12,

  height = 4.5,

  dpi = 600,

  bg = "white"

)


# ============================================================
# Part 9. Comparison between Mean and Median
# ============================================================


# 28. 设置 Mean 和 Median 共用的纵坐标范围
# ------------------------------------------------------------

# Evolutionary distance

evo_range <- range(

  c(

    celltype_df$Evo_distance_mean,

    celltype_df$Evo_distance_median

  ),

  na.rm = TRUE

)


# Number of aligned species

species_range <- range(

  c(

    celltype_df$Species_number_mean,

    celltype_df$Species_number_median

  ),

  na.rm = TRUE

)


# 29. Evolutionary distance Mean vs Median
# ------------------------------------------------------------

p1 <- p_evo2 +

  scale_y_continuous(

    limits = evo_range,

    breaks = scales::breaks_pretty(n = 5),

    labels = scales::label_number(accuracy = 0.01),

    expand = expansion(mult = c(0.08, 0.10))

  ) +

  labs(

    title = "Mean",

    y = "Evolutionary distance"

  ) +

  theme(

    plot.title = element_text(

      hjust = 0.5,

      face = "bold",

      size = 14

    )

  )


p2 <- p_evo_median2 +

  scale_y_continuous(

    limits = evo_range,

    breaks = scales::breaks_pretty(n = 5),

    labels = scales::label_number(accuracy = 0.01),

    expand = expansion(mult = c(0.08, 0.10))

  ) +

  labs(

    title = "Median",

    y = "Evolutionary distance"

  ) +

  theme(

    plot.title = element_text(

      hjust = 0.5,

      face = "bold",

      size = 14

    )

  )


p1 | p2


# 30. Number of aligned species Mean vs Median
# ------------------------------------------------------------

p3 <- p_species2 +

  scale_y_continuous(

    limits = species_range,

    breaks = scales::breaks_pretty(n = 5),

    expand = expansion(mult = c(0.08, 0.10))

  ) +

  labs(

    y = "Number of aligned species\n(Alignment >= 90% of bases)"

  )


p4 <- p_species_median2 +

  scale_y_continuous(

    limits = species_range,

    breaks = scales::breaks_pretty(n = 5),

    expand = expansion(mult = c(0.08, 0.10))

  ) +

  labs(

    y = "Number of aligned species\n(Alignment >= 90% of bases)"

  )


p3 | p4


# 31. 将四张图拼在一起
# ------------------------------------------------------------

# 左上角：Evolutionary distance Mean
# 右上角：Evolutionary distance Median
# 左下角：Aligned species Mean
# 右下角：Aligned species Median

p_compare_mean_median <- (

  (p1 | p2) /

  (p3 | p4)

)

p_compare_mean_median


# 32. 保存 Mean 和 Median 的比较图
# ------------------------------------------------------------

ggsave(

  "Fig4F_Mean_vs_Median_comparison.pdf",

  plot = p_compare_mean_median,

  width = 12,

  height = 9,

  bg = "white"

)


ggsave(

  "Fig4F_Mean_vs_Median_comparison.png",

  plot = p_compare_mean_median,

  width = 12,

  height = 9,

  dpi = 600,

  bg = "white"

)