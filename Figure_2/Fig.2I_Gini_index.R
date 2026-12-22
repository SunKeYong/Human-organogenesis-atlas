# ------------------------------------------------------------
# 1. 清空变量，加载软件包
# ------------------------------------------------------------

rm(list = ls(all.names = TRUE))
Sys.umask("022")

library(data.table)
library(ggplot2)
library(scattermore)
library(patchwork)


# ------------------------------------------------------------
# 2. 设置工作路径
# ------------------------------------------------------------

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list14")


# ------------------------------------------------------------
# 3. 读取数据
# ------------------------------------------------------------

peak <- fread(
  "../Files/HE_Peak_anno_meta.csv",
  select = c(
    "Fig2F_UMAP_1",
    "Fig2F_UMAP_2",
    "Fig2F_Peak_ID",
    "Gini_score"
  )
)

head(peak)
dim(peak)

table(peak$Fig2F_Peak_ID, useNA = "ifany")

summary(peak$Gini_score)


# ------------------------------------------------------------
# 4. 修改列名
# ------------------------------------------------------------

colnames(peak) <- c(
  "UMAP_1",
  "UMAP_2",
  "Peak_ID",
  "Gini"
)

peak$Peak_ID <- as.factor(peak$Peak_ID)

levels(peak$Peak_ID)

head(peak)


# ------------------------------------------------------------
# 5. 随机打乱绘图顺序，保留全部 peaks
# ------------------------------------------------------------

set.seed(123)

peak <- peak[sample.int(nrow(peak))]


# ------------------------------------------------------------
# 6. 设置 Peak ID 的颜色
# 沿用之前 Fig.2I.R 的配色
# ------------------------------------------------------------

color_set <- c(
  "#DC5F36",
  "#D464A0",
  "#E78F3F",
  "#B382CE",
  "#AEE5A4",
  "#2F6EAF",
  "#90A27C",
  "#EAA0A0",
  "#572B9B",
  "#E4EE9E",
  "#C4C48E",
  "#667653",
  "#98B6CB",
  "#2A509C",
  "#887983",
  "#2B5575",
  "#46ADD1",
  "#A83B9F",
  "#C07C32",
  "#D7E9F6"
)

stopifnot(nlevels(peak$Peak_ID) <= length(color_set))

color_set <- color_set[seq_len(nlevels(peak$Peak_ID))]

names(color_set) <- levels(peak$Peak_ID)

color_set


# ------------------------------------------------------------
# 7. 设置 Gini-index 的颜色
# ------------------------------------------------------------

gini_color <- c(
  "#003B73",
  "#0077B6",
  "#00A6CA",
  "#A6D8E7",
  "#E6F2F5",
  "#F7F7F7",
  "#FDE0D2",
  "#FCA082",
  "#F45B47",
  "#D71935",
  "#A50026"
)


# ------------------------------------------------------------
# 8. 设置两张图共用的绘图主题
# ------------------------------------------------------------

theme_umap <- theme_void() +

  theme(

    aspect.ratio = 1,

    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),

    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),

    plot.title = element_text(
      size = 16,
      hjust = 0.5,
      colour = "black",
      margin = margin(b = 5)
    ),

    legend.position = "bottom",

    legend.title = element_text(
      size = 11,
      colour = "black"
    ),

    legend.text = element_text(
      size = 9,
      colour = "black"
    ),

    legend.key = element_blank(),

    plot.margin = margin(8, 8, 8, 8)

  )


# ------------------------------------------------------------
# 9. 绘制 Peak ID UMAP
# ------------------------------------------------------------

p1 <- ggplot(
  peak,
  aes(
    x = UMAP_1,
    y = UMAP_2,
    colour = Peak_ID
  )
) +

  geom_scattermore(
    pixels = c(2000, 2000),
    pointsize = 1,
    alpha = 0.5
  ) +

  scale_colour_manual(
    values = color_set,
    labels = function(x) gsub("_", " ", x),
    na.value = "grey85"
  ) +

  scale_x_continuous(
    expand = expansion(mult = 0.03)
  ) +

  scale_y_continuous(
    expand = expansion(mult = 0.03)
  ) +

  labs(
    title = "cCRE identity",
    colour = NULL
  ) +

  guides(
    colour = guide_legend(
      ncol = 4,
      byrow = TRUE,
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  ) +

  theme_umap +

  theme(
    legend.text = element_text(size = 8),
    legend.key.width = unit(0.4, "cm"),
    legend.key.height = unit(0.4, "cm")
  )

p1


# ------------------------------------------------------------
# 10. 绘制 Gini-index UMAP
# ------------------------------------------------------------

p2 <- ggplot(
  peak,
  aes(
    x = UMAP_1,
    y = UMAP_2,
    colour = Gini
  )
) +

  geom_scattermore(
    pixels = c(2000, 2000),
    pointsize = 1,
    alpha = 0.5
  ) +

  scale_colour_gradientn(

    colours = gini_color,

    limits = c(0, 1),

    breaks = c(0, 1),

    labels = c("0", "1"),

    na.value = "grey85",

    name = "Gini-index"

  ) +

  scale_x_continuous(
    expand = expansion(mult = 0.03)
  ) +

  scale_y_continuous(
    expand = expansion(mult = 0.03)
  ) +

  labs(
    title = "Gini-index"
  ) +

  guides(
    colour = guide_colourbar(
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(3.5, "cm"),
      barheight = unit(0.4, "cm"),
      frame.colour = "black",
      frame.linewidth = 0.3,
      ticks = FALSE
    )
  ) +

  theme_umap

p2


# ------------------------------------------------------------
# 11. 将两张 UMAP 左右拼接
# ------------------------------------------------------------

p12 <- p1 + p2 +

  plot_layout(
    ncol = 2,
    widths = c(1, 1)
  )

p12


# ------------------------------------------------------------
# 12. 保存 Peak ID UMAP
# ------------------------------------------------------------

ggsave(
  filename = "Fig2F_Peak_ID_UMAP.pdf",
  plot = p1,
  width = 6.5,
  height = 7.5,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = "Fig2F_Peak_ID_UMAP.png",
  plot = p1,
  width = 6.5,
  height = 7.5,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ------------------------------------------------------------
# 13. 保存 Gini-index UMAP
# ------------------------------------------------------------

ggsave(
  filename = "Fig2F_Gini_index_UMAP.pdf",
  plot = p2,
  width = 6.5,
  height = 7.2,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = "Fig2F_Gini_index_UMAP.png",
  plot = p2,
  width = 6.5,
  height = 7.2,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ------------------------------------------------------------
# 14. 保存左右拼图
# ------------------------------------------------------------

ggsave(
  filename = "Fig2F_Peak_ID_Gini_UMAP.pdf",
  plot = p12,
  width = 13,
  height = 7.5,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = "Fig2F_Peak_ID_Gini_UMAP.png",
  plot = p12,
  width = 13,
  height = 7.5,
  units = "in",
  dpi = 600,
  bg = "white"
)