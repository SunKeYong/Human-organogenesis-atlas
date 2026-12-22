# HE peak 注释、四类区域的比例统计及饼图

Sys.umask("022")
options(scipen = 999)

library(data.table)
library(GenomicRanges)
library(ArchR)
library(ggplot2)

project <- "/home/sunkeyong/Human_em/Process_data_for_publish"
setwd(file.path(project, "Ckeck_list18"))
setDTthreads(4)

# 1. 读取原始 BED 坐标，取每条 peak 中心的 1 bp
he <- fread("../Files/HE_Peak_anno_meta.csv", select = c("chr", "start", "end"))
stopifnot(nrow(he) > 0, !anyNA(he), all(he$end - he$start == 501L))

peaks <- GRanges(he$chr, IRanges(start = he$start + 1L, end = he$end))
center <- resize(peaks, width = 1L, fix = "center")

# 2. 读取 ArchR 内置 hg38 注释，按基因方向定义启动子
addArchRGenome("hg38", install = FALSE)
ref <- getGeneAnnotation()
stopifnot(all(he$chr %in% seqlevels(ref$genes)))

promoter <- promoters(ref$genes, upstream = 2000L, downstream = 100L)

# 3. 按中心点分类，Promoter 优先
in_gene <- overlapsAny(center, ref$genes, ignore.strand = TRUE)
in_exon <- overlapsAny(center, ref$exons, ignore.strand = TRUE)
in_promoter <- overlapsAny(center, promoter, ignore.strand = TRUE)

peak_type <- rep("Distal", nrow(he))
peak_type[in_gene & !in_exon] <- "Intronic"
peak_type[in_gene & in_exon] <- "Exonic"
peak_type[in_promoter] <- "Promoter"

he$ArchR_peakType <- peak_type
fwrite(he, "HE_ArchR_peakType.csv")

# 4. 统计四类 peak 的数量和百分比
peak_order <- c("Promoter", "Intronic", "Exonic", "Distal")

peak_stat <- as.data.frame(table(factor(he$ArchR_peakType, levels = peak_order)))
colnames(peak_stat) <- c("Peak_type", "Count")
peak_stat$Percentage <- 100 * peak_stat$Count / nrow(he)

print(peak_stat)
fwrite(peak_stat, "HE_ArchR_peakType_summary.csv")

# 5. 设置饼图颜色和标签
peak_colors <- c(
  Promoter = "#FF0019",
  Intronic = "#FFC000",
  Exonic   = "#00B83F",
  Distal   = "#3048D8"
)

peak_stat$Label <- sprintf("%s\n%.2f%%", peak_stat$Peak_type, peak_stat$Percentage)

# 6. 绘制饼图，标签放在扇区外侧
p <- ggplot(peak_stat, aes(x = 1, y = Count, fill = Peak_type)) +
  geom_col(
    width = 1, color = "black", linewidth = 0.4,
    position = position_stack(reverse = TRUE)
  ) +
  geom_text(
    aes(x = 1.78, label = Label, group = Peak_type),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    size = 4.5, color = "black", lineheight = 1
  ) +
  coord_polar(theta = "y", start = 0) +
  xlim(0.5, 2.05) +
  scale_fill_manual(values = peak_colors) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(5, 5, 5, 5),
    plot.background = element_rect(fill = "white", color = NA)
  )

if (interactive()) print(p)

# 7. 保存 PDF 和 600 dpi PNG
ggsave("HE_ArchR_peakType_pie.pdf", plot = p,
       width = 14, height = 14, units = "cm", bg = "white")

ggsave("HE_ArchR_peakType_pie.png", plot = p,
       width = 14, height = 14, units = "cm", dpi = 600, bg = "white")
