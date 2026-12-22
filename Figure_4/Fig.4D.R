# 画Fig4D 
# 1. 加载需要的包
Sys.umask("022")
#
library(data.table)
library(ggplot2)
library(ggrastr)
library(RColorBrewer)
library(tibble)
library(patchwork)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list2")


# 2. 读取 peak 注释信息
meta <- fread(
  "../Files/HE_Peak_anno_meta.csv",
  select = c(1, 37, 38, 40),
  data.table = FALSE
)

colnames(meta) <- c("Peaks", "x", "y", "clade")
head(meta)
dim(meta)

# 3. 读取各个细胞类型的 peak 信息
peak_cell <- fread(
  "../Files/HE_peaks_by_celltypes.csv",
  drop = 1,
  data.table = FALSE
)
#
dim(peak_cell)
head(peak_cell[, 1:10])
peak_cell[-1] <- lapply(peak_cell[-1], as.logical)
#
# 4. 将两张表按照 peak ID 匹配
idx <- match(meta$Peaks, peak_cell$Peaks)
sum(is.na(idx))
peak_cell <- peak_cell[idx, ]
identical(meta$Peaks, peak_cell$Peaks)

# 5. 查看 C1–C11 各自包含多少个亚型
celltypes <- colnames(peak_cell)[-1]
major <- sub("\\..*", "", celltypes)
table(major)

# 6. 先以 C1 为例，提取 C1 的所有 peaks
# 先单独写一个 C1，方便理解。
C1_cols <- grep("^C1\\.", colnames(peak_cell), value = TRUE)
C1_cols
C1_peak <- peak_cell[, C1_cols]
C1_index <- rowSums(C1_peak) > 0
C1_df <- meta[C1_index, ]
dim(C1_df)
head(C1_df)
table(C1_df$clade)
round(prop.table(table(C1_df$clade)) * 100, 2)

#7. 批量提取 C1–C11 的 peaks
# 将刚才 C1 的代码写成一个简单的循环。
groups <- paste0("C", 1:11)
#
peak_list <- list()

for (i in groups) {

  cols <- grep(paste0("^", i, "\\."),
               colnames(peak_cell),
               value = TRUE)

  index <- rowSums(peak_cell[, cols, drop = FALSE]) > 0

  peak_list[[i]] <- meta[index, ]

}
#
sapply(peak_list, nrow)
#
head(peak_list[["C1"]])
head(peak_list[["C10"]])

# 8. 分别计算每个大类的密度颜色
my_color <- colorRampPalette(
  rev(brewer.pal(11, "Spectral"))
)
#
for (i in groups) {
  df <- peak_list[[i]]
  df$color <- densCols(
    x = df$x,
    y = df$y,
    bandwidth = c(5, 5),
    nbin = 256,
    colramp = my_color
  )
  peak_list[[i]] <- df
}
head(peak_list[["C1"]])
#
rects <- rects[, c("clade",
                   "xmin", "xmax",
                   "ymin", "ymax",
                   "label_x", "label_y",
                   "hjust")]


# 10. 分别计算 C1–C11 的红框百分比
rect_list <- list()
for (i in groups) {
  df <- peak_list[[i]]
  box <- rects
  counts <- table(df$clade)
  box$count <- as.numeric(counts[box$clade])
  box$percent <- box$count / nrow(df) * 100
  box$label <- sprintf("%.2f%%", box$percent)
  rect_list[[i]] <- box
}
#
rect_list[["C1"]]
#
# 11. 批量绘制 C1–C11 三角热图
# 绘图参数和刚才的全体 peaks 三角热图保持一致。
plot_list <- list()
for (i in groups) {
  df <- peak_list[[i]]
  box <- rect_list[[i]]
  p <- ggplot() +
    geom_point_rast(
      data = df,
      aes(x = x, y = y, color = color),
      size = 0.3,
      raster.dpi = 600,
      dev = "ragg"
    ) +
    scale_color_identity() +
    geom_rect(
      data = box,
      aes(xmin = xmin, xmax = xmax,
          ymin = ymin, ymax = ymax),
      color = "red",
      fill = NA,
      linetype = "dashed",
      linewidth = 0.8
    ) +
    geom_label(
      data = box,
      aes(x = label_x, y = label_y,
          label = label, hjust = hjust),
      color = "#B22222",
      fill = "white",
      fontface = "bold",
      size = 3,
      label.size = 0,
      label.padding = grid::unit(0.12, "lines")
    ) +
    coord_fixed(
      xlim = c(0, 446),
      ylim = c(0, 446),
      expand = FALSE
    ) +
    labs(
      title = i,
      subtitle = paste0(format(nrow(df), big.mark = ","), " peaks"),
      x = expression("Number of species with alignment " <= 10 * "%"),
      y = expression("Number of species with alignment " >= 90 * "%")
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold")
    )
  plot_list[[i]] <- p
}

# 12. 单独查看某个大类的三角热图
plot_list[["C1"]]
plot_list[["C2"]]
plot_list[["C10"]]
plot_list[["C11"]]

# 13. 将 11 张三角热图拼在一起
# 3 列、4 行。
p_all <- wrap_plots(
  plot_list,
  ncol = 3,
  nrow = 4
)

p_all
#
ggsave(
  "C1-C11_triangle_density.pdf",
  plot = p_all,
  width = 18,
  height = 24,
  bg = "white"
)
#
#
# 14. 分别保存每个大类的三角热图
for (i in groups) {
  ggsave(
    filename = paste0(i, "_triangle_density.pdf"),
    plot = plot_list[[i]],
    width = 6,
    height = 6,
    bg = "white"
  )

}
#




# 15. 提取 C1 和 C10 的数据
df1 <- peak_list[["C1"]]
df10 <- peak_list[["C10"]]
box1 <- rect_list[["C1"]]
box10 <- rect_list[["C10"]]
n_species <- 446
col1 <- "#BD242B"
col10 <- "#185A94"

# 16. 将 C10 镜像到右上三角
# C1 保留原始坐标。
df1$plot_x <- df1$x
df1$plot_y <- df1$y
#C10 沿着 x + y = 446 这条对角线进行镜像。
df10$plot_x <- n_species - df10$y
df10$plot_y <- n_species - df10$x
#合并两组数据。
df_square <- rbind(df1, df10)
head(df_square)


# 17. 先绘制基础正方形热图
p_square <- ggplot() +

  geom_point_rast(
    data = df_square,
    aes(x = plot_x, y = plot_y, color = color),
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

  theme_classic()

p_square



#18. 准备 C1 的矩形框
# 
line1 <- with(box1, rbind(
  # 下边
  data.frame(x = xmin, y = ymin,
             xend = xmax, yend = ymin),
  # 上边
  data.frame(x = xmin, y = ymax,
             xend = xmax, yend = ymax),
  # 左边
  data.frame(x = xmin, y = ymin,
             xend = xmin, yend = ymax),
  # 右边
  data.frame(x = xmax, y = ymin,
             xend = xmax, yend = ymax)
))
line1 <- subset(line1, x + y < n_species)
line1$xend <- pmin(line1$xend, n_species - line1$y)
line1$yend <- pmin(line1$yend, n_species - line1$x)


# 19. 将 C10 的矩形框镜像到右上角
# C1 和 C10 的矩形框范围完全相同，所以可以直接对刚才处理好的边线进行镜像。
line10 <- data.frame(

  x = n_species - line1$y,
  y = n_species - line1$x,

  xend = n_species - line1$yend,
  yend = n_species - line1$xend

)

# 20. 添加两组矩形框
p_square1 <- p_square +

  geom_segment(
    data = line1,
    aes(x = x, y = y,
        xend = xend, yend = yend),
    color = col1,
    linewidth = 0.5,
    linetype = "dashed"
  ) +

  geom_segment(
    data = line10,
    aes(x = x, y = y,
        xend = xend, yend = yend),
    color = col10,
    linewidth = 0.5,
    linetype = "dashed"
  )

p_square1


#21. 添加中间的对角线
#沿用之前的画法，先画一条稍粗的白线，再叠加一条细灰线。
p_square2 <- p_square1 +

  geom_abline(
    intercept = n_species,
    slope = -1,
    color = "white",
    linewidth = 0.8
  ) +

  geom_abline(
    intercept = n_species,
    slope = -1,
    color = "#555555",
    linewidth = 0.25
  )

p_square2


# 22. 调整 C1 百分比标签的位置
# 为了避免百分比文字跨过对角线，需要稍微调整之前的标签坐标。
box1$plot_x <- pmax(
  24,
  pmin(box1$label_x, n_species - 34)
)

box1$plot_y <- pmax(
  9,
  pmin(box1$label_y, n_species - 24 - box1$plot_x)
)

box1$hjust <- 0.5


# 23. 调整 C10 百分比标签的位置
# 两个大类的 14 个区域顺序一致，直接镜像 C1 的标签位置即可。
box10$plot_x <- n_species - box1$plot_y

box10$plot_y <- n_species - box1$plot_x

box10$hjust <- 0.5

box10$hjust[box10$plot_x > 426] <- 0.7



# 24. 添加 C1 和 C10 的百分比
label_size <- 3.5
p_square3 <- p_square2 +

  geom_label(
    data = box1,
    aes(x = plot_x, y = plot_y,
        label = label, hjust = hjust),
    color = col1,
    fill = "white",
    size = label_size,
    fontface = "bold",
    label.size = 0,
    label.padding = grid::unit(0.1, "lines")
  ) +

  geom_label(
    data = box10,
    aes(x = plot_x, y = plot_y,
        label = label, hjust = hjust),
    color = col10,
    fill = "white",
    size = label_size,
    fontface = "bold",
    label.size = 0,
    label.padding = grid::unit(0.1, "lines")
  )

p_square3


# 25. 添加细胞类型名称和 peak 数量
#先准备两个标签。
text1 <- paste0(
  "C1: CNS neurons\n",
  format(nrow(df1), big.mark = ","),
  " peaks"
)

text10 <- paste0(
  "C10: White blood cells\n",
  format(nrow(df10), big.mark = ","),
  " peaks"
)

p_square4 <- p_square3 +

  annotate(
    "label",
    x = 0.16 * n_species,
    y = 0.14 * n_species,
    label = text1,
    color = col1,
    fill = "white",
    fontface = "bold",
    size = 3.2,
    label.size = 0
  ) +

  annotate(
    "label",
    x = 0.80 * n_species,
    y = 0.70 * n_species,
    label = text10,
    color = col10,
    fill = "white",
    fontface = "bold",
    size = 3.2,
    label.size = 0
  )

p_square4


# 26. 设置上下左右四个坐标轴
# 首先定义坐标轴刻度。
axis_breaks <- c(0, 100, 200, 300, 400, 446)
# 由于 C10 进行了镜像，顶部和右侧的坐标轴需要反向显示，同时交换原来的 X、Y 轴含义。
p_square5 <- p_square4 +

  scale_x_continuous(

    name = expression("C1: species with alignment " <= 10 * "%"),

    breaks = axis_breaks,

    sec.axis = sec_axis(
      transform = ~ n_species - .,
      name = expression("C10: species with alignment " >= 90 * "%"),
      breaks = axis_breaks
    )

  ) +

  scale_y_continuous(

    name = expression("C1: species with alignment " >= 90 * "%"),

    breaks = axis_breaks,

    sec.axis = sec_axis(
      transform = ~ n_species - .,
      name = expression("C10: species with alignment " <= 10 * "%"),
      breaks = axis_breaks
    )

  )

p_square5




# 27. 调整主题和坐标轴颜色
p_square_final <- p_square5 +

  labs(
    title = "C1 and C10: paired evolutionary density maps",
    caption = "C10 is reflected across the anti-diagonal. Density colors are scaled within each class."
  ) +

  theme_classic(base_size = 11) +

  theme(

    axis.title.x.bottom = element_text(
      color = col1,
      margin = margin(t = 8)
    ),

    axis.title.y.left = element_text(
      color = col1,
      margin = margin(r = 8)
    ),

    axis.title.x.top = element_text(
      color = col10,
      margin = margin(b = 8)
    ),

    axis.title.y.right = element_text(
      color = col10,
      margin = margin(l = 8)
    ),

    plot.title = element_text(
      face = "bold",
      size = 13,
      hjust = 0.5
    ),

    plot.caption = element_text(
      size = 8,
      hjust = 0.5
    ),

    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.5
    ),

    plot.margin = margin(12, 12, 12, 12)

  )

p_square_final


# 28. 保存最终图片
# 保存 PDF，方便后续在 Adobe Illustrator 中编辑。
ggsave(
  "C1_C10_combined_square_density.pdf",
  plot = p_square_final,
  width = 8,
  height = 8,
  useDingbats = FALSE,
  bg = "white"
)
#
ggsave(
  "C1_C10_combined_square_density.png",
  plot = p_square_final,
  width = 8,
  height = 8,
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)