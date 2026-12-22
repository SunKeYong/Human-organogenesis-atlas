# 画Fig4B
#
Sys.umask("022")
# 1. 加载包，读取数据
library(data.table)
library(ggplot2)
library(ggrastr)
library(tibble)
setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list2")

df <- fread(
  "../Files/HE_Peak_anno_meta.csv",
  select = c("Fig4B_axis_x",
             "Fig4B_axis_y",
             "Fig4B_color",
             "Fig4B_Evolution clade")
)

colnames(df) <- c("x", "y", "color", "clade")

head(df)
dim(df)

# 2. 查看各个进化分类的数量和比例
table(df$clade)

round(prop.table(table(df$clade)) * 100, 2)

# 3. 先绘制基础三角热图
# 先不加红框和百分比，单独看一下三角图。
p <- ggplot() +
  geom_point_rast(
    data = df,
    aes(x = x, y = y, color = color),
    size = 0.3,
    raster.dpi = 600,
    dev = "ragg"
  ) +
  scale_color_identity() +
  coord_fixed(
    xlim = c(0, 446),
    ylim = c(0, 446),
    expand = FALSE
  ) +
  labs(
    x = expression("Number of species with alignment " <= 10 * "%"),
    y = expression("Number of species with alignment " >= 90 * "%")
  ) +
  theme_classic()

p


# 4. 定义红框的位置
# define scale
rects <- tribble(
  ~clade,                                      ~xmin, ~xmax, ~ymin, ~ymax,

  "Highly_conserved",                              0,    25,   345,   446,

  "Primate_evolving",                              0,   100,   220,   250,
  "Anthropoid_evolving",                           0,   100,   170,   200,
  "Catarrhine_evolving",                           0,   100,    90,   110,
  "Apes_evolving",                                 0,    25,     0,    20,

  "Primate_specific",                            195,   226,   220,   250,
  "Anthropoid_specific",                         245,   276,   170,   200,
  "Catarrhine_specific",                         330,   356,    90,   110,
  "Apes_specific",                               425,   446,     0,    20,

  "Anthropoid_evolving_nonprimate_depleted",     195,   226,   170,   200,

  "Catarrhine_evolving_nonprimate_depleted",     195,   226,    90,   110,
  "Catarrhine_evolving_nonanthropoid_depleted",  245,   276,    90,   110,

  "Apes_evolving_nonanthropoid_depleted",        245,   276,     0,    20,
  "Apes_evolving_noncatarrhine_depleted",        330,   356,     0,    20
)



# 5. 计算每个红框的百分比
# 依据进化分类信息
counts <- table(df$clade)

rects$count <- as.numeric(counts[rects$clade])

rects$percent <- rects$count / nrow(df) * 100

rects$label <- sprintf("%.2f%%", rects$percent)

rects


# 6. 添加红色虚线框
p1 <- p +
  geom_rect(
    data = rects,
    aes(xmin = xmin, xmax = xmax,
        ymin = ymin, ymax = ymax),
    color = "red",
    fill = NA,
    linetype = "dashed",
    linewidth = 0.8
  )

p1

# 7. 设置百分比标签的位置
# 默认将百分比放在每个红框的上方。
rects$label_x <- (rects$xmin + rects$xmax) / 2
rects$label_y <- rects$ymax + 10
rects$hjust <- 0.5
#调整左右两侧的标签，避免超出绘图范围。
rects$label_x[rects$label_x < 22] <- 22
rects$label_x[rects$label_x > 424] <- 424
#左上角的 Highly_conserved 单独调整到红框右侧。
i <- rects$clade == "Highly_conserved"
rects$label_x[i] <- 33
rects$label_y[i] <- 395.5
rects$hjust[i] <- 0
# 8. 添加百分比标签
p2 <- p1 +
  geom_label(
    data = rects,
    aes(x = label_x, y = label_y,
        label = label, hjust = hjust),
    color = "#B22222",
    fill = "white",
    fontface = "bold",
    size = 3,
    label.size = 0,
    label.padding = grid::unit(0.12, "lines")
  )

p2
# 9. 保存图片
ggsave(
  "Fig4B.pdf",
  plot = p2,
  width = 6,
  height = 6,
  bg = "white"
)

ggsave(
  "Fig4B.png",
  plot = p2,
  width = 6,
  height = 6,
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)