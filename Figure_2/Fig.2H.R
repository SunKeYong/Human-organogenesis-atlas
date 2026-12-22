# Fig. 2H  胚胎 cCRE 的开放细胞类型数
# 分别与 ZhangKai、SCREEN V4、EpiMap 比较，输出饼图和 100% 堆叠柱状图

rm(list = ls(all.names = TRUE))
Sys.umask("022")

library(data.table)
library(GenomicRanges)
library(ggplot2)

# 1. 输入和输出路径

project <- "/home/sunkeyong/Human_em/Process_data_for_publish"
input <- file.path(project, "Files")
output <- file.path(project, "Ckeck_list15", "Fig2H.revised_3")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

bed_files <- c(
  ZhangKai = "ZhangKai_cell.filter.bed",
  SCREEN_V4 = "GRCh38-cCREs.V4.filter.bed",
  EpiMap = "epimap.hg38.sort.uniq.bed"
)

titles <- c(
  ZhangKai = "Overlap with adult cCREs (Zhang et al.)",
  SCREEN_V4 = "Overlap with SCREEN V4 cCREs",
  EpiMap = "Overlap with EpiMap regions"
)

# 2. 以胚胎注释表为全集，按坐标匹配各细胞类型的开放矩阵

he <- fread(file.path(input, "HE_Peak_anno_meta.csv"),
            select = c("chr", "start", "end"))
stopifnot(!anyNA(he), all(he$end > he$start))

he$Peaks <- paste0(he$chr, ":", he$start, "-", he$end)
calls <- fread(file.path(input, "HE_peaks_by_celltypes.csv"), drop = 1)
celltypes <- grep("^C[0-9]+\\.[0-9]+$", names(calls), value = TRUE)

stopifnot(length(celltypes) == ncol(calls) - 1L, length(celltypes) > 0,
          !anyDuplicated(celltypes), !anyDuplicated(he$Peaks),
          !anyNA(calls$Peaks), !anyDuplicated(calls$Peaks))

idx <- match(he$Peaks, calls$Peaks)
if (anyNA(idx)) stop("开放矩阵缺少 ", sum(is.na(idx)), " 个胚胎 cCRE。")

# 逐列累加，只需读取一次开放矩阵
n_open <- integer(nrow(calls))
for (ct in celltypes) {
  x <- as.logical(calls[[ct]])
  if (anyNA(x)) stop("请检查开放矩阵的 ", ct, " 列。")
  n_open <- n_open + x
}

he$n_open <- n_open[idx]
stopifnot(all(he$n_open >= 1L), all(he$n_open <= length(celltypes)))
message("胚胎 cCRE 数 = ", nrow(he), "，细胞类型数 = ", length(celltypes))
rm(calls, n_open, idx, x)
invisible(gc())

# 3. 按开放细胞类型数分组。保留 1 至 9，10 及以上合并
bins <- pmin(he$n_open, 10L)
bin_names <- c(as.character(1:9), "\u226510")
group_ids <- c("Full_list", "Non_overlap", "Overlap")
group_text <- c("All cCREs", "No overlap", "Overlap")
full_count <- tabulate(bins, nbins = 10)

# 4. 分别与三个参考数据集比较
# BED 为 0-based 半开区间，转换为 GRanges 时只将起点加 1。
# 任一单独的参考区间重叠至少 50 bp 即命中，多个短重叠不相加。
# 每个参考数据集独立分组，命中多个区间的同一胚胎 cCRE 只计一次。

he_gr <- GRanges(he$chr, IRanges(he$start + 1L, he$end))
results <- list()

for (ref in names(bed_files)) {

  bed <- fread(file.path(input, bed_files[ref]), sep = "\t",
               header = FALSE, select = 1:3)
  setnames(bed, c("chr", "start", "end"))
  stopifnot(nrow(bed) > 0L, !anyNA(bed), all(bed$end > bed$start))

  ref_gr <- GRanges(bed$chr, IRanges(bed$start + 1L, bed$end))
  hit <- countOverlaps(he_gr, ref_gr, minoverlap = 50L,
                       ignore.strand = TRUE) > 0L

  counts <- cbind(
    Full_list   = full_count,
    Non_overlap = tabulate(bins[!hit], nbins = 10),
    Overlap     = tabulate(bins[hit], nbins = 10)
  )

  totals <- colSums(counts)
  stopifnot(totals[1] == nrow(he), all(totals > 0),
            all(counts[, 1] == counts[, 2] + counts[, 3]))

  # 每个组用自己的 cCRE 总数作分母
  percent <- 100 * prop.table(counts, margin = 2)
  stopifnot(all(abs(colSums(percent) - 100) < 1e-8))

  results[[ref]] <- data.table(
    Dataset = ref,
    Group = rep(group_ids, each = 10),
    Open_cell_types = rep(bin_names, times = 3),
    Count = as.vector(counts),
    Total = rep(totals, each = 10),
    Percent = as.vector(percent)
  )

  message(ref, "  未重叠 = ", totals[2], "，重叠 = ", totals[3])
  rm(bed, ref_gr, hit)
  invisible(gc())
}

# 5. 保存三个数据集的计数、组内百分比及总体重叠率

result <- rbindlist(results)
fwrite(result, file.path(output, "Fig2H.distribution.csv"), bom = TRUE)

summary_table <- result[, .(
  All_cCREs = sum(Count[Group == "Full_list"]),
  Non_overlap = sum(Count[Group == "Non_overlap"]),
  Overlap = sum(Count[Group == "Overlap"])
), by = Dataset]

summary_table[, Overlap_percent := 100 * Overlap / All_cCREs]
fwrite(summary_table, file.path(output, "Fig2H.overlap_summary.csv"))
print(summary_table)

# 6. 两种图共用相同的十组颜色和标签
col_set <- c(
  "#FC3048", "#4D5681", "#539963", "#9F509D", "#FC8653",
  "#F5DB70", "#86A9CF", "#C77FB4", "#E3A680", "#00CCDC"
)
names(col_set) <- bin_names
key_labels <- expression(1, 2, 3, 4, 5, 6, 7, 8, 9, "" >= 10)
font <- "Helvetica"

# 7. 堆叠柱状图。三根柱子分别是全部、未重叠和重叠。

make_bar <- function(d, heading, group_names) {
  d$Group <- factor(d$Group, levels = group_ids)
  d$Open_cell_types <- factor(d$Open_cell_types, levels = bin_names)

  ggplot(d, aes(x = Group, y = Percent, fill = Open_cell_types)) +
    geom_col(width = 0.66, position = position_stack(reverse = TRUE),
             colour = "white", linewidth = 0.09) +
    scale_x_discrete(labels = group_names, expand = expansion(add = 0.56)) +
    scale_y_continuous(breaks = seq(0, 100, 20), expand = expansion(mult = 0)) +
    scale_fill_manual(
      values = col_set,
      labels = key_labels,
      guide = guide_legend(reverse = TRUE)
    ) +
    coord_cartesian(ylim = c(0, 100)) +
    labs(
      tag = "H",
      title = heading,
      x = NULL,
      y = "Embryonic cCREs (%)",
      fill = "No. of cell types"
    ) +
    theme_classic(base_size = 9, base_family = font) +
    theme(
      plot.tag = element_text(size = 13, face = "bold", hjust = 0, vjust = 1),
      plot.tag.position = c(0.005, 0.995),
      plot.title = element_text(size = 10, hjust = 0.5, margin = margin(b = 10)),
      axis.text = element_text(size = 8, colour = "black"),
      axis.text.x = element_text(lineheight = 1.15, margin = margin(t = 6)),
      axis.title.y = element_text(margin = margin(r = 6)),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks = element_line(linewidth = 0.3),
      axis.ticks.x = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 8.5, margin = margin(b = 5)),
      legend.text = element_text(size = 8),
      legend.key.size = grid::unit(4.5, "mm"),
      legend.key.spacing.y = grid::unit(0.75, "mm"),
      legend.box.spacing = grid::unit(4, "mm"),
      plot.margin = margin(7, 8, 7, 7)
    )
}


# 8. 饼图。从右侧开始，逆时针依次画 1 至 ≥10 组

draw_pie <- function(values, cx, label) {
  cy <- 35
  radius <- 16.8
  angle <- 2 * pi * c(0, cumsum(values)) / sum(values)
  mid <- (angle[-1] + angle[-length(angle)]) / 2
  show <- which(values > 0)

  for (i in show) {
    a <- seq(angle[i], angle[i + 1], length.out = 360)
    polygon(c(cx, cx + radius * cos(a)), c(cy, cy + radius * sin(a)),
            col = col_set[i], border = "#232830", lwd = 0.58)
  }

  # 标签沿圆周等距避让，扇区角度仍由原始计数决定
  label_angle <- mid
  if (length(show) > 1) {
    gap <- 0.205 * seq_along(show)
    label_angle[show] <- isoreg(mid[show] - gap)$yf + gap
  }
  for (i in show) {
    a <- label_angle[i]
    x0 <- cx + radius * cos(mid[i])
    y0 <- cy + radius * sin(mid[i])
    x1 <- cx + (radius + 1.42) * cos(a)
    y1 <- cy + (radius + 1.42) * sin(a)
    if (i == 10) x1 <- x1 + 1.25 * sign(cos(a))
    segments(x0, y0, x1, y1, col = "#3D4248", lwd = 0.55)
    tx <- cx + (radius + 3.9) * cos(a)
    ty <- cy + (radius + 3.9) * sin(a)
    if (i == 10) tx <- tx + 1.8 * sign(cos(a))
    text(tx, ty, key_labels[i], cex = 0.90)
  }
  text(cx, 7.9, label, cex = 1)
}

# 每套数据的三个饼图等大，从左到右与堆叠柱状图的三根柱子对应
draw_pies <- function(d, heading, group_names) {
  par(mar = rep(0, 4), family = font, xaxs = "i", yaxs = "i", ps = 8)
  plot.new()
  plot.window(xlim = c(0, 183), ylim = c(0, 67), asp = 1)
  text(4.6, 62.3, "H", font = 2, cex = 1.62)
  text(73, 62.3, heading, cex = 1.25)

  centres <- c(25, 73, 121)
  for (j in 1:3) {
    values <- d$Count[d$Group == group_ids[j]]
    draw_pie(values, centres[j], group_names[j])
  }

  text(163, 48.5, "No. of cell types", cex = 1.05)
  for (i in 1:10) {
    x <- if (i <= 5) 152 else 165
    y <- 43 - ((i - 1) %% 5) * 5.3
    rect(x, y - 1.8, x + 3.6, y + 1.8,
         col = col_set[i], border = "#232830", lwd = 0.55)
    text(x + 5, y, key_labels[i], adj = c(0, 0.5), cex = 1)
  }
}

# 9. 保存独立图片。矢量格式为 PDF 和 SVG，位图分辨率为 600 dpi。

save_figure <- function(name, draw, width_mm, height_mm) {
  path <- file.path(output, name)
  w <- width_mm / 25.4
  h <- height_mm / 25.4

  if (font == "Helvetica") {
    pdf(paste0(path, ".pdf"), width = w, height = h, family = font, useDingbats = FALSE)
  } else {
    grDevices::cairo_pdf(paste0(path, ".pdf"), width = w, height = h, family = font)
  }
  draw()
  dev.off()

  svglite::svglite(paste0(path, ".svg"), width = w, height = h, bg = "white")
  draw()
  dev.off()

  ragg::agg_png(paste0(path, ".png"), width = w, height = h, units = "in",
                res = 600, background = "white")
  draw()
  dev.off()

  ragg::agg_tiff(paste0(path, ".tiff"), width = w, height = h, units = "in",
                 res = 600, compression = "lzw", background = "white")
  draw()
  dev.off()
}

# 10. 每个参考数据集分别出图。另存一份三页 PDF，每页上方为饼图，下方为柱状图。

pdf(file.path(output, "Fig2H.all.pdf"), width = 183/25.4, height = 163/25.4,
    family = font, useDingbats = FALSE)

for (ref in names(bed_files)) {
  d <- results[[ref]]
  heading <- titles[[ref]]
  totals <- d$Total[match(group_ids, d$Group)]
  group_names <- paste0(group_text, "\n(n = ",
                        format(totals, big.mark = ",", scientific = FALSE, trim = TRUE), ")")

  p <- make_bar(d, heading, group_names)
  save_figure(paste0("Fig2H.", ref, ".stacked"), function() print(p), 125, 92)
  save_figure(paste0("Fig2H.", ref, ".pie"),
              function() draw_pies(d, heading, group_names), 183, 67)

  par(fig = c(0, 1, 96/163, 1), new = FALSE)
  draw_pies(d, heading, group_names)
  bottom <- grid::viewport(x = 0.5, y = 47/163, width = 125/183, height = 88/163)
  print(p + labs(tag = NULL, title = NULL), newpage = FALSE, vp = bottom)
}

dev.off()
message("图和统计表已保存至 ", output)
