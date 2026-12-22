# ============================================================
# Fig.4E
# Evolutionary distance on Fig2F UMAP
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
library(grid)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list5")


# 3. 读取全部 peak 的UMAP坐标和进化距离
# ------------------------------------------------------------

df <- fread(

  "../Files/HE_Peak_anno_meta.csv",

  select = c(

    "Fig2F_UMAP_1",

    "Fig2F_UMAP_2",

    "Evolutionary_distance"

  ),

  data.table = FALSE

)

colnames(df) <- c(

  "UMAP_1",

  "UMAP_2",

  "Evo_distance"

)

head(df)

dim(df)

# 1016382 peaks


# 4. 查看数据分布
# ------------------------------------------------------------

summary(df$UMAP_1)

summary(df$UMAP_2)

summary(df$Evo_distance)

colSums(is.na(df))


# 5. 随机打乱所有 peak 的绘制顺序
# ------------------------------------------------------------

# 避免原始数据排列顺序影响颜色覆盖

set.seed(447)

df <- df[sample.int(nrow(df)), ]

rownames(df) <- NULL


# 6. 设置连续变量颜色
# ------------------------------------------------------------

# 沿用之前的蓝色、白色、红色渐变

evo_colors <- rev(

  brewer.pal(11, "RdBu")

)[1:10]

evo_colors


# 7. 设置散点绘图参数
# ------------------------------------------------------------

point_size <- 0.18

point_alpha <- 0.15

raster_dpi <- 400


# 8. 绘制 Evo-distance UMAP
# ------------------------------------------------------------

p_evo <- ggplot(

  df,

  aes(

    x = UMAP_1,

    y = UMAP_2,

    color = Evo_distance

  )

) +


  # 绘制散点

  geom_point_rast(

    size = point_size,

    alpha = point_alpha,

    shape = 16,

    stroke = 0,

    raster.dpi = raster_dpi,

    dev = "ragg"

  ) +


  # 设置连续颜色范围

  scale_color_gradientn(

    colors = evo_colors,

    limits = c(0, 1),

    breaks = c(0, 1),

    labels = c("0", "1"),

    oob = scales::squish,

    na.value = "grey80",

    name = "Evo-distance",

    guide = guide_colorbar(

      direction = "horizontal",

      barwidth = unit(25, "mm"),

      barheight = unit(3.5, "mm"),

      frame.colour = "black",

      frame.linewidth = 0.35,

      ticks = FALSE

    )

  ) +


  # 设置坐标轴两侧的留白

  scale_x_continuous(

    expand = expansion(mult = 0.03)

  ) +

  scale_y_continuous(

    expand = expansion(mult = 0.03)

  ) +


  # 设置标题

  labs(

    title = "Evo-distance",

    x = NULL,

    y = NULL

  ) +


  theme_void() +


  theme(

    # 正方形绘图区域

    aspect.ratio = 1,


    # 白色背景

    panel.background = element_rect(

      fill = "white",

      color = NA

    ),


    # 黑色边框

    panel.border = element_rect(

      fill = NA,

      color = "black",

      linewidth = 0.65

    ),


    plot.background = element_rect(

      fill = "white",

      color = NA

    ),


    # 标题居中

    plot.title = element_text(

      size = 14,

      color = "black",

      hjust = 0.5,

      margin = margin(b = 4)

    ),


    # 图例放在右下角

    legend.position = "bottom",

    legend.justification = "right",

    legend.direction = "horizontal",

    legend.title.position = "top",


    legend.title = element_text(

      size = 11,

      color = "black",

      hjust = 0.5

    ),


    legend.text = element_text(

      size = 10,

      color = "black"

    ),


    legend.box.spacing = unit(1.5, "mm"),

    legend.margin = margin(0, 8, 0, 0),

    plot.margin = margin(5, 5, 5, 5)

  )


p_evo


# 9. 保存PDF
# ------------------------------------------------------------

ggsave(

  "Fig4E_Fig2F_UMAP_Evo_distance.pdf",

  plot = p_evo,

  device = grDevices::cairo_pdf,

  width = 5,

  height = 5.9,

  units = "in",

  bg = "white"

)


# 10. 保存PNG
# ------------------------------------------------------------

ggsave(

  "Fig4E_Fig2F_UMAP_Evo_distance.png",

  plot = p_evo,

  device = ragg::agg_png,

  width = 5,

  height = 5.9,

  units = "in",

  dpi = 600,

  bg = "white"

)