# ------------------------------------------------------------
# 1. 清空变量，加载软件包
# ------------------------------------------------------------

rm(list = ls(all.names = TRUE))
Sys.umask("022")

library(data.table)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list14")


# ------------------------------------------------------------
# 2. 读取数据
# ------------------------------------------------------------

peak <- fread(
  "../Files/HE_Peak_anno_meta.csv",
  select = c("Fig2F_Peak_ID", "ArchR_peakType")
)

head(peak)
dim(peak)

table(peak$Fig2F_Peak_ID, useNA = "ifany")
table(peak$ArchR_peakType, useNA = "ifany")


# ------------------------------------------------------------
# 3. 区分 Universal cCREs 和其他 cCREs
# ------------------------------------------------------------

peak$Fig2F_Peak_ID <- trimws(peak$Fig2F_Peak_ID)

universal_name <- grep(
  "^Universal",
  unique(peak$Fig2F_Peak_ID),
  value = TRUE,
  ignore.case = TRUE
)

universal_name

stopifnot(length(universal_name) == 1)
stopifnot(!anyNA(peak$Fig2F_Peak_ID))
stopifnot(all(peak$Fig2F_Peak_ID != ""))

peak$Group <- ifelse(
  peak$Fig2F_Peak_ID == universal_name,
  "Universal",
  "Other"
)

table(peak$Group)


# ------------------------------------------------------------
# 4. 统计四种基因组区域中的 cCRE 数量
# ------------------------------------------------------------

region <- c("Promoter", "Intronic", "Exonic", "Distal")

stopifnot(all(peak$ArchR_peakType %in% region))

count <- table(
  peak$Group,
  peak$ArchR_peakType
)

count <- count[c("Universal", "Other"), region]

count

# 各组的 cCRE 总数
rowSums(count)

# 各区域的 cCRE 总数
colSums(count)

# 全部 cCRE 数量
sum(count)


# ------------------------------------------------------------
# 5. 计算各区域的分布比例
# ------------------------------------------------------------

percentage <- prop.table(count, margin = 1) * 100

round(percentage, 2)


# ------------------------------------------------------------
# 6. 计算 Odds Ratio 和 Fisher's exact test
# ------------------------------------------------------------

result <- list()

for (i in region) {

  # Universal cCREs 中属于该区域的数量
  a <- count["Universal", i]

  # Universal cCREs 中不属于该区域的数量
  b <- sum(count["Universal", ]) - a

  # Other cCREs 中属于该区域的数量
  c1 <- count["Other", i]

  # Other cCREs 中不属于该区域的数量
  d <- sum(count["Other", ]) - c1


  # 构建 2 × 2 列联表

  mat <- matrix(
    c(a, b, c1, d),
    nrow = 2,
    byrow = TRUE
  )

  rownames(mat) <- c("Universal", "Other")

  colnames(mat) <- c("Target_region", "Other_regions")

  print(i)
  print(mat)


  # Fisher's exact test

  test <- fisher.test(
    mat,
    alternative = "two.sided",
    conf.level = 0.95
  )


  # 整理结果

  result[[i]] <- data.frame(

    Region = i,

    Universal_n = a,

    Other_n = c1,

    Universal_percent = a / (a + b) * 100,

    Other_percent = c1 / (c1 + d) * 100,

    OR = as.numeric(test$estimate),

    CI_lower = test$conf.int[1],

    CI_upper = test$conf.int[2],

    P_value = test$p.value

  )

}


# ------------------------------------------------------------
# 7. 合并结果并进行 FDR 校正
# ------------------------------------------------------------

result <- rbindlist(result)

result$FDR <- p.adjust(
  result$P_value,
  method = "BH"
)

result


# ------------------------------------------------------------
# 8. 添加显著性标记
# ------------------------------------------------------------

result$Significance <- ifelse(
  result$FDR < 0.0001, "***",
  ifelse(
    result$FDR < 0.001, "**",
    ifelse(result$FDR < 0.01, "*", "NS")
  )
)

result


# ------------------------------------------------------------
# 9. 保存结果
# ------------------------------------------------------------

fwrite(
  result,
  file = "Fig2I_Universal_cCRE_Odds_Ratio.csv"
)

fwrite(
  as.data.frame.matrix(count),
  file = "Fig2I_Universal_cCRE_counts.csv",
  row.names = TRUE
)

fwrite(
  as.data.frame.matrix(percentage),
  file = "Fig2I_Universal_cCRE_percentage.csv",
  row.names = TRUE
)



# ------------------------------------------------------------
# 10. 整理绘图数据
# ------------------------------------------------------------

library(ggplot2)

plot_data <- as.data.frame(result)

plot_data$Region <- factor(
  plot_data$Region,
  levels = c("Distal", "Exonic", "Intronic", "Promoter")
)

# 根据 OR 设置颜色分组

plot_data$Direction <- ifelse(
  plot_data$OR > 1,
  "Enriched",
  "Depleted"
)

# 整理 OR 和 95% CI 的文字标签

plot_data$Label <- sprintf(
  "%.3f (%.3f–%.3f)",
  plot_data$OR,
  plot_data$CI_lower,
  plot_data$CI_upper
)

plot_data


# ------------------------------------------------------------
# 11. 设置颜色
# ------------------------------------------------------------

color_set <- c(
  "Enriched" = "#D95F50",
  "Depleted" = "#3979B9"
)


# ------------------------------------------------------------
# 12. 绘制 Odds Ratio 和 95% CI
# ------------------------------------------------------------

p <- ggplot(
  plot_data,
  aes(x = OR, y = Region, color = Direction)
) +

  # OR = 1 参考线
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey40"
  ) +

  # 95% 置信区间
  geom_errorbarh(
    aes(xmin = CI_lower, xmax = CI_upper),
    height = 0.18,
    linewidth = 0.7
  ) +

  # OR 点
  geom_point(
    size = 2.5
  ) +

  # 右侧标注 OR 和 95% CI
  geom_text(
    aes(label = Label),
    x = Inf,
    hjust = -0.1,
    size = 3.5,
    color = "black"
  ) +

  # 设置颜色
  scale_color_manual(
    values = color_set
  ) +

  # X 轴使用对数坐标
  scale_x_log10(
    breaks = c(0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 6, 8),
    expand = expansion(mult = c(0.1, 0.1))
  ) +

  scale_y_discrete(
    expand = expansion(add = 0.6)
  ) +

  labs(
    x = "Odds ratio (95% CI)",
    y = NULL
  ) +

  coord_cartesian(
    clip = "off"
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "none",

    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),

    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),

    axis.title.x = element_text(
      size = 13,
      color = "black",
      margin = margin(t = 8)
    ),

    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),

    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),

    plot.margin = margin(10, 135, 10, 10)
  )

p


# ------------------------------------------------------------
# 13. 保存 PDF
# ------------------------------------------------------------

ggsave(
  filename = "Fig2I_Universal_cCRE_Odds_Ratio.pdf",
  plot = p,
  width = 6.5,
  height = 3.2,
  units = "in",
  device = cairo_pdf
)


# ------------------------------------------------------------
# 14. 保存 PNG
# ------------------------------------------------------------

ggsave(
  filename = "Fig2I_Universal_cCRE_Odds_Ratio.png",
  plot = p,
  width = 6.5,
  height = 3.2,
  units = "in",
  dpi = 600,
  bg = "white"
)