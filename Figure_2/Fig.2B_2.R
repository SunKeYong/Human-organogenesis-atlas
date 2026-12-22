# ------------------------------------------------------------
# 1. 清空变量，加载软件包
# ------------------------------------------------------------

rm(list = ls(all.names = TRUE))
Sys.umask("022")

library(data.table)
library(ggplot2)
library(grid)


# ------------------------------------------------------------
# 2. 设置工作路径
# ------------------------------------------------------------

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list16/phyloP100way_profile")


# ------------------------------------------------------------
# 3. 读取 phyloP100way 计算结果
# ------------------------------------------------------------

df <- fread("phyloP100way.10bp.csv")

head(df)
dim(df)

table(df$Group)


# ------------------------------------------------------------
# 4. 设置分组顺序
# ------------------------------------------------------------

df$Group <- factor(
  df$Group,
  levels = c(
    "Promoter",
    "Exonic",
    "Intronic",
    "Distal",
    "Shuffle"
  )
)


# ------------------------------------------------------------
# 5. 设置颜色
# ------------------------------------------------------------

color_set <- c(
  "Promoter" = "#EE1436",
  "Exonic"   = "#00AC44",
  "Intronic" = "#F4B600",
  "Distal"   = "#3349D9",
  "Shuffle"  = "#535353"
)


# ------------------------------------------------------------
# 6. 绘制 phyloP100way 平均保守性曲线
# ------------------------------------------------------------

p <- ggplot(
  df,
  aes(
    x = Position_bp,
    y = Mean_phyloP100way,
    colour = Group
  )
) +

  # 保守性曲线
  geom_line(
    linewidth = 0.75,
    lineend = "round",
    linejoin = "round",
    key_glyph = "point"
  ) +

  # 设置颜色
  scale_colour_manual(
    values = color_set,
    name = NULL
  ) +

  # X 轴
  scale_x_continuous(
    breaks = seq(-200, 200, 100),
    expand = c(0, 0)
  ) +

  # Y 轴
  scale_y_continuous(
    breaks = seq(0, 1.2, 0.3),
    labels = function(x) sprintf("%.1f", x),
    expand = c(0, 0)
  ) +

  # 设置坐标范围
  coord_cartesian(
    xlim = c(-250, 250),
    ylim = c(0, 1.35)
  ) +

  # 设置标题和坐标轴名称
  labs(
    tag = "a",
    title = "Average phyloP100way score",
    x = "Distance from cCRE center (bp)",
    y = NULL
  ) +

  # 设置图例
  guides(
    colour = guide_legend(
      nrow = 2,
      byrow = FALSE,
      override.aes = list(
        shape = 15,
        size = 3.6
      )
    )
  ) +

  # 设置绘图主题
  theme_bw(
    base_size = 9,
    base_family = "Helvetica"
  ) +

  theme(

    # 绘图区宽高比例
    aspect.ratio = 0.92,

    # 左上角标签
    plot.tag = element_text(
      face = "bold",
      size = 13,
      hjust = 0,
      vjust = 1
    ),

    plot.tag.position = c(0.01, 0.995),

    # 标题
    plot.title = element_text(
      size = 10,
      hjust = 0.5,
      margin = margin(b = 7)
    ),

    # 网格线
    panel.grid.minor = element_blank(),

    panel.grid.major = element_line(
      colour = "#E6E8EA",
      linewidth = 0.25
    ),

    # 黑色边框
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.45
    ),

    # 坐标轴文字
    axis.text = element_text(
      size = 8.5,
      colour = "black"
    ),

    axis.text.x = element_text(
      margin = margin(t = 4)
    ),

    axis.text.y = element_text(
      margin = margin(r = 4)
    ),

    axis.title.x = element_text(
      size = 9,
      margin = margin(t = 5)
    ),

    axis.ticks = element_blank(),

    # 图例
    legend.position = "bottom",

    legend.text = element_text(
      size = 8,
      colour = "black"
    ),

    legend.key = element_blank(),

    legend.key.size = unit(4.7, "mm"),

    legend.key.spacing.x = unit(2, "mm"),

    legend.box.spacing = unit(2.5, "mm"),

    legend.margin = margin(0, 0, 0, 0),

    # 图片边距
    plot.margin = margin(5, 8, 6, 5)

  )

p


# ------------------------------------------------------------
# 7. 保存 PDF
# ------------------------------------------------------------

ggsave(
  filename = "phyloP100way.10bp.pdf",
  plot = p,
  width = 86,
  height = 96,
  units = "mm",
  family = "Helvetica",
  useDingbats = FALSE,
  bg = "white"
)


# ------------------------------------------------------------
# 8. 保存 PNG
# ------------------------------------------------------------

ggsave(
  filename = "phyloP100way.10bp.png",
  plot = p,
  width = 86,
  height = 96,
  units = "mm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)


# ------------------------------------------------------------
# 9. 保存 SVG
# ------------------------------------------------------------

ggsave(
  filename = "phyloP100way.10bp.svg",
  plot = p,
  width = 86,
  height = 96,
  units = "mm",
  device = svglite::svglite,
  bg = "white"
)


# ------------------------------------------------------------
# 10. 保存 TIFF
# ------------------------------------------------------------

ggsave(
  filename = "phyloP100way.10bp.tiff",
  plot = p,
  width = 86,
  height = 96,
  units = "mm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)