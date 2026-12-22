# ============================================================
# Comparison between Apes_specific peaks and other peaks
# ============================================================


# 1. 加载需要的包
# ------------------------------------------------------------

Sys.umask("022")

library(data.table)
library(ggplot2)
library(dplyr)
library(tidyr)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list2")


# 2. 读取 peak 注释信息
# ------------------------------------------------------------

peak_meta <- fread(
  "../Files/HE_Peak_anno_meta.csv",
  select = c("Fig4B_Evolution clade",
             "ArchR_peakType",
             "TE_overlap",
             "phastCons470way",
             "Gini_score",
             "CRE_Mappability_50bp"),
  data.table = FALSE
)

colnames(peak_meta) <- c(
  "clade",
  "Peak_type",
  "TE_overlap",
  "Conservation",
  "Gini",
  "Alignment"
)

head(peak_meta)

dim(peak_meta)

table(peak_meta$clade)

table(peak_meta$Peak_type)

table(peak_meta$TE_overlap)


# 3. 将全部 peaks 分成两个互不重叠的组
# ------------------------------------------------------------

group_order <- c(
  "Other peaks",
  "Apes_specific"
)

peak_meta$Group <- ifelse(
  peak_meta$clade == "Apes_specific",
  "Apes_specific",
  "Other peaks"
)

peak_meta$Group <- factor(
  peak_meta$Group,
  levels = group_order
)

table(peak_meta$Group)

# Other peaks       1004329
# Apes_specific       12053


# ============================================================
# Part 1. Genomic distribution of Apes_specific peaks
# ============================================================


# 4. 设置 peak 注释类型的排列顺序
# ------------------------------------------------------------

region_order <- c(
  "Promoter",
  "Intronic",
  "Exonic",
  "Distal"
)

peak_meta$Peak_type <- factor(
  peak_meta$Peak_type,
  levels = region_order
)

table(peak_meta$Peak_type)


# 5. 统计两组 peaks 在不同基因组区域中的数量
# ------------------------------------------------------------

peak_table <- table(
  Group = peak_meta$Group,
  Annotation = peak_meta$Peak_type
)

peak_table


# 查看每组 peak 的总数量

rowSums(peak_table)


# 6. 计算各个区域在每组 peaks 中的比例
# ------------------------------------------------------------

peak_prop <- prop.table(
  peak_table,
  margin = 1
)

peak_prop

round(peak_prop * 100, 2)


# 7. 卡方检验
# ------------------------------------------------------------

annotation_test <- chisq.test(peak_table)

annotation_test

annotation_test$p.value


# 设置P值标签

p_label <- if (annotation_test$p.value == 0) {

  "Pearson chi-square P < 2.2e-16"

} else {

  sprintf(
    "Pearson chi-square P = %.3g",
    annotation_test$p.value
  )

}


# 8. 整理绘图数据
# ------------------------------------------------------------

region_df <- as.data.frame(
  peak_table,
  responseName = "Count"
)

region_df


# 计算组内比例及堆积柱的位置

region_df <- region_df %>%

  group_by(Group) %>%

  arrange(Annotation, .by_group = TRUE) %>%

  mutate(

    Proportion = Count / sum(Count),

    Top = cumsum(Proportion),

    Bottom = Top - Proportion,

    Mid = (Top + Bottom) / 2,

    Label = sprintf("%.1f%%", Proportion * 100)

  ) %>%

  ungroup()


# 设置横坐标

region_df$x <- match(
  region_df$Group,
  group_order
)

region_df


# 9. 设置较小比例的标签位置
# ------------------------------------------------------------

# 比例小于3.5%的区域将标签放在柱子外侧

small_df <- subset(
  region_df,
  Proportion < 0.035 & Count > 0
)

small_df$label_y <- pmax(
  small_df$Mid,
  0.026
)

small_df


# 10. 设置颜色和横坐标标签
# ------------------------------------------------------------

region_colors <- c(

  Distal = "#4DBBD5",

  Exonic = "#E64B35",

  Intronic = "#00A087",

  Promoter = "#3C5488"

)


# 在横坐标中添加每组 peak 的数量

x_labels <- paste0(
  group_order,
  "\n(n = ",
  format(
    rowSums(peak_table),
    big.mark = ",",
    trim = TRUE
  ),
  ")"
)

x_labels


# 11. 绘制基因组区域分布比例堆积柱形图
# ------------------------------------------------------------

p_region <- ggplot(region_df) +

  geom_rect(

    aes(
      xmin = x - 0.27,
      xmax = x + 0.27,
      ymin = Bottom,
      ymax = Top,
      fill = Annotation
    ),

    color = "#272727",

    linewidth = 0.28

  ) +


  # 添加柱子内部的百分比标签

  geom_text(

    data = subset(
      region_df,
      Proportion >= 0.035
    ),

    aes(
      x = x,
      y = Mid,
      label = Label
    ),

    size = 3

  ) +


  # 较小比例的区域添加引导线

  geom_segment(

    data = small_df,

    aes(
      x = x + 0.27,
      xend = x + 0.345,
      y = Mid,
      yend = label_y
    ),

    linewidth = 0.27

  ) +


  # 添加柱子外部的百分比标签

  geom_text(

    data = small_df,

    aes(
      x = x + 0.37,
      y = label_y,
      label = Label
    ),

    hjust = 0,

    size = 2.85

  ) +


  scale_x_continuous(

    breaks = c(1, 2),

    labels = x_labels,

    limits = c(0.55, 2.64),

    expand = c(0, 0)

  ) +


  scale_y_continuous(

    breaks = seq(0, 1, 0.2),

    labels = scales::label_percent(),

    limits = c(0, 1.02),

    expand = c(0, 0)

  ) +


  scale_fill_manual(

    values = region_colors,

    breaks = names(region_colors)

  ) +


  labs(

    x = NULL,

    y = "Percentage of peaks",

    fill = "Peak annotation",

    caption = p_label

  ) +


  theme_classic(base_size = 10) +

  theme(

    axis.text.x = element_text(
      color = "black",
      size = 9
    ),

    axis.text.y = element_text(
      color = "black",
      size = 9
    ),

    plot.caption = element_text(
      size = 8,
      hjust = 0.5
    ),

    legend.position = "right"

  )

p_region


# 12. 保存基因组区域分布图
# ------------------------------------------------------------

ggsave(
  "Apes_specific_peak_annotation.pdf",
  plot = p_region,
  width = 5.5,
  height = 4.5,
  bg = "white"
)

ggsave(
  "Apes_specific_peak_annotation.png",
  plot = p_region,
  width = 5.5,
  height = 4.5,
  dpi = 300,
  bg = "white"
)


# 13. 保存基因组区域分布统计结果
# ------------------------------------------------------------

write.csv(
  peak_table,
  "Apes_specific_peak_annotation_count.csv"
)

write.csv(
  peak_prop,
  "Apes_specific_peak_annotation_proportion.csv"
)


# 保存卡方检验结果

annotation_stats <- data.frame(

  Test = "Pearson chi-square",

  Chi_square = unname(annotation_test$statistic),

  DF = unname(annotation_test$parameter),

  P_value = annotation_test$p.value

)

annotation_stats

write.csv(
  annotation_stats,
  "Apes_specific_peak_annotation_chisq.csv",
  row.names = FALSE
)


# ============================================================
# Part 2. TE overlap, Conservation, Gini and Alignment
# ============================================================


# 14. 整理四个指标的数据
# ------------------------------------------------------------

dat <- peak_meta %>%

  transmute(

    Group = Group,

    TE_status = factor(
      TE_overlap,
      levels = c("other", "TE_element"),
      labels = c("Non-TE", "TE")
    ),

    Conservation = as.numeric(Conservation),

    Gini = as.numeric(Gini),

    Alignment = as.numeric(Alignment)

  )

head(dat)

dim(dat)


# 查看各个指标的数据分布

table(dat$Group)

table(dat$TE_status, useNA = "ifany")

summary(dat$Conservation)

summary(dat$Gini)

summary(dat$Alignment)


# 15. 统计 TE overlap 的数量及比例
# ------------------------------------------------------------

te_table <- table(

  Group = dat$Group,

  TE_status = dat$TE_status

)

te_table


# 计算组内比例

te_prop <- prop.table(
  te_table,
  margin = 1
)

te_prop

round(te_prop * 100, 2)


# 16. TE overlap 卡方检验
# ------------------------------------------------------------

te_test <- chisq.test(
  te_table,
  correct = FALSE
)

te_test

te_p <- te_test$p.value

te_p


# 17. 整理 TE overlap 堆积柱形图的数据
# ------------------------------------------------------------

te_df <- as.data.frame(
  te_table,
  responseName = "Count"
)

te_df <- te_df %>%

  group_by(Group) %>%

  mutate(

    Proportion = Count / sum(Count),

    Label = sprintf("%.1f%%", 100 * Proportion),

    Metric = "TE"

  ) %>%

  ungroup()

te_df


# 18. 将 Conservation、Gini 和 Alignment 转换成长格式
# ------------------------------------------------------------

box_df <- dat %>%

  dplyr::select(
    Group,
    Conservation,
    Gini,
    Alignment
  ) %>%

  pivot_longer(

    cols = -Group,

    names_to = "Metric",

    values_to = "Score"

  ) %>%

  filter(is.finite(Score))

head(box_df)

dim(box_df)

table(box_df$Metric, box_df$Group)


# 19. 比较两组 peaks 的 Conservation、Gini 和 Alignment
# ------------------------------------------------------------

# Wilcoxon rank-sum test

box_tests <- box_df %>%

  group_by(Metric) %>%

  summarise(

    N_other = sum(Group == "Other peaks"),

    N_apes = sum(Group == "Apes_specific"),

    Median_other = median(
      Score[Group == "Other peaks"]
    ),

    Median_apes = median(
      Score[Group == "Apes_specific"]
    ),

    P = wilcox.test(

      Score[Group == "Apes_specific"],

      Score[Group == "Other peaks"],

      exact = FALSE

    )$p.value,

    .groups = "drop"

  )

box_tests


# 20. 合并四个指标的统计检验结果
# ------------------------------------------------------------

te_stats <- data.frame(

  Metric = "TE",

  N_other = sum(te_table["Other peaks", ]),

  N_apes = sum(te_table["Apes_specific", ]),

  TE_proportion_other = te_prop["Other peaks", "TE"],

  TE_proportion_apes = te_prop["Apes_specific", "TE"],

  P = te_p

)


# 合并TE卡方检验和三个Wilcoxon检验

test_results <- bind_rows(
  te_stats,
  box_tests
)

test_results


# 21. 对四个检验进行 BH 多重检验校正
# ------------------------------------------------------------

test_results$P_BH <- p.adjust(
  test_results$P,
  method = "BH"
)


# 设置P值标签

test_results$P_label <- ifelse(

  test_results$P_BH == 0,

  "BH P < 2.2e-16",

  sprintf(
    "BH P = %.3g",
    test_results$P_BH
  )

)

test_results


# 22. 设置四个指标的绘图顺序
# ------------------------------------------------------------

metric_order <- c(

  "TE",

  "Conservation",

  "Gini",

  "Alignment"

)


te_df$Metric <- factor(
  te_df$Metric,
  levels = metric_order
)

box_df$Metric <- factor(
  box_df$Metric,
  levels = metric_order
)


# 按绘图顺序排列统计结果

test_results <- test_results[
  match(metric_order, test_results$Metric),
]

test_results


# 23. 设置四个面板的名称及P值
# ------------------------------------------------------------

panel_names <- c(

  TE = "TE overlap",

  Conservation = "Conservation\n(phastCons470way)",

  Gini = "Gini",

  Alignment = "Alignment\n(50 bp Umap)"

)


panel_labels <- setNames(

  paste0(

    panel_names[test_results$Metric],

    "\n",

    test_results$P_label

  ),

  test_results$Metric

)

panel_labels


# 24. 设置绘图颜色
# ------------------------------------------------------------

group_colors <- c(

  "Non-TE" = "#43A5D8",

  "TE" = "#BEBEBE",

  "Other peaks" = "#BEBEBE",

  "Apes_specific" = "#43A5D8"

)


# 25. 绘制 TE、Conservation、Gini 和 Alignment 比较图
# ------------------------------------------------------------

p_compare <- ggplot() +


  # TE overlap 堆积柱形图

  geom_col(

    data = te_df,

    aes(
      x = Group,
      y = Proportion,
      fill = TE_status
    ),

    width = 0.55,

    color = "#272727",

    linewidth = 0.28

  ) +


  # TE overlap 百分比标签

  geom_text(

    data = te_df,

    aes(
      x = Group,
      y = Proportion,
      label = Label,
      group = TE_status
    ),

    position = position_stack(vjust = 0.5),

    size = 3

  ) +


  # Conservation、Gini 和 Alignment 箱线图

  geom_boxplot(

    data = box_df,

    aes(
      x = Group,
      y = Score,
      fill = Group
    ),

    width = 0.55,

    outlier.shape = NA,

    linewidth = 0.35,

    show.legend = FALSE

  ) +


  # 将四个指标排列在同一行

  facet_wrap(

    ~ Metric,

    nrow = 1,

    labeller = as_labeller(panel_labels)

  ) +


  scale_fill_manual(

    values = group_colors,

    breaks = c("Non-TE", "TE"),

    name = "TE overlap"

  ) +


  scale_x_discrete(

    labels = c(

      "Other peaks" = "Other\npeaks",

      "Apes_specific" = "Apes_specific"

    )

  ) +


  scale_y_continuous(

    breaks = seq(0, 1, 0.25)

  ) +


  coord_cartesian(

    ylim = c(0, 1)

  ) +


  labs(

    x = NULL,

    y = "Score or proportion"

  ) +


  theme_classic(base_size = 10) +


  theme(

    legend.position = "bottom",

    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 10
    ),

    axis.text.x = element_text(
      color = "black",
      size = 8
    ),

    axis.text.y = element_text(
      color = "black",
      size = 9
    ),

    panel.spacing = unit(0.6, "cm")

  )

p_compare


# 26. 保存四个指标的比较图
# ------------------------------------------------------------

ggsave(
  "Apes_specific_TE_Conservation_Gini_Alignment.pdf",
  plot = p_compare,
  width = 10,
  height = 4.5,
  bg = "white"
)

ggsave(
  "Apes_specific_TE_Conservation_Gini_Alignment.png",
  plot = p_compare,
  width = 10,
  height = 4.5,
  dpi = 300,
  bg = "white"
)


# 27. 保存统计结果
# ------------------------------------------------------------

write.csv(
  te_table,
  "Apes_specific_TE_count.csv"
)

write.csv(
  te_prop,
  "Apes_specific_TE_proportion.csv"
)

write.csv(
  test_results,
  "Apes_specific_TE_Conservation_Gini_Alignment_statistics.csv",
  row.names = FALSE
)