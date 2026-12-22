# Fig. 2G 与补充图 e
# 5 个数据集两两比较，输出 1、10、50 bp 三张 peak 图和一张碱基覆盖图
# 所有热图的行是参照集，列是被统计的数据集。分母始终取该列的总数。

rm(list = ls(all.names = TRUE))
Sys.umask("022")
options(scipen = 999)

library(data.table)
library(GenomicRanges)

if (!requireNamespace("ragg", quietly = TRUE)) stop("输出 PNG 需要安装 ragg")
if (!capabilities("cairo")) stop("输出 PDF 需要 R 支持 Cairo")

# 1. 设置路径

project <- "/home/sunkeyong/Human_em/Process_data_for_publish"
input <- file.path(project, "Files")
output <- file.path(project, "Ckeck_list17", "revised")
peak_tags <- c("1" = "G", "10" = "G", "50" = "G")
base_tag <- "e"

dir.create(output, recursive = TRUE, showWarnings = FALSE)
setwd(output)


# 2. 读取五个数据集。每行是一条原始区间，保留各文件的全部染色体。

he <- fread(file.path(input, "HE_Peak_anno_meta.csv"),
            select = c("chr", "start", "end"))

read_bed <- function(filename) {
  x <- fread(file.path(input, filename), sep = "\t", header = FALSE, select = 1:3)
  setnames(x, c("chr", "start", "end"))
  x
}

bed <- list(
  "This study" = he,
  "EpiMap" = read_bed("epimap.hg38.sort.uniq.bed"),
  "SCREEN" = read_bed("GRCh38-cCREs.V4.filter.bed"),
  "Zhang et al. (2021)" = read_bed("ZhangKai_cell.filter.bed"),
  "TSS" = read_bed("TSS_up2kb_down200bp.bed")
)

# 五个输入均使用 hg38 BED 坐标。若读入了表头或混用 chr1 与 1，先检查源文件。
for (id in names(bed)) {
  x <- bed[[id]]
  if (!nrow(x) || anyNA(x) || !is.numeric(x$start) || !is.numeric(x$end)) {
    stop(id, " 含空值或非数值坐标，请核对文件表头和分隔符")
  }
  if (!all(is.finite(x$start) & is.finite(x$end) &
           x$start >= 0 & x$end > x$start & x$end <= .Machine$integer.max &
           x$start == floor(x$start) & x$end == floor(x$end))) {
    stop(id, " 存在无效的 BED 坐标")
  }
  chrom <- unique(as.character(x$chr))
  if (any(!nzchar(chrom)) || any(chrom != trimws(chrom)) ||
      any(grepl("^([0-9]+|X|Y|M|MT)$", chrom)) ||
      !any(chrom %in% paste0("chr", 1:22))) {
    stop(id, " 请检查染色体名称，当前输入应统一使用 chr1、chr2 等名称")
  }
  message(id, "    ", nrow(x), " intervals    ", paste(head(chrom, 5), collapse = ", "))
}
rm(x)

# HE 的 start 对应 snapATAC2_start。当前版本的每个区间长 501 bp。
# 这里只提示输入变化，所有分母均从实际读入的区间计算。
if (nrow(he) != 1016382L || any(he$end - he$start != 501L)) {
  warning("HE 的行数或长度与核对过的版本不同，请核查输入版本和坐标")
}
raw_bp <- vapply(bed, function(x) sum(as.numeric(x$end) - x$start), numeric(1))

# BED 为左闭右开区间。转换到 GRanges 只把起点加 1。
chromosomes <- unique(unlist(lapply(bed, function(x) unique(x$chr))))

peaks <- lapply(bed, function(x) {
  GRanges(seqnames = factor(as.character(x$chr), levels = chromosomes),
          ranges = IRanges(start = as.integer(x$start) + 1L, end = as.integer(x$end)),
          seqinfo = Seqinfo(seqnames = chromosomes))
})

rm(he, bed)
invisible(gc())

datasets <- names(peaks)
n <- length(datasets)
peak_total <- vapply(peaks, length, integer(1))

empty_matrix <- matrix(0, nrow = n, ncol = n,
                       dimnames = list(datasets, datasets))


# 3. Peak overlap
# 例如第 2 行第 1 列为 This study 中命中 EpiMap 的 peak 数。
# 同一条 peak 命中多个区间仍只计一次，不将多个短重叠的长度相加。

thresholds <- c(1L, 10L, 50L)
peak_count <- list()

for (bp in thresholds) {
  m <- empty_matrix
  # 自身比较也执行同一阈值。短于阈值的区间保留在分母中。
  diag(m) <- vapply(peaks, function(x) sum(width(x) >= bp), numeric(1))
  peak_count[[as.character(bp)]] <- m
}

# 每对数据只做一次区间匹配，用实际相交长度分别计算三个阈值。
for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {
    message("Peak overlap    ", datasets[i], " / ", datasets[j])

    a <- peaks[[i]]
    b <- peaks[[j]]
    hits <- findOverlaps(a, b, minoverlap = 1L, ignore.strand = TRUE)
    ia <- queryHits(hits)
    ib <- subjectHits(hits)

    overlap_bp <- pmin(end(a)[ia], end(b)[ib]) -
                  pmax(start(a)[ia], start(b)[ib]) + 1L

    for (bp in thresholds) {
      key <- as.character(bp)
      keep <- overlap_bp >= bp
      peak_count[[key]][j, i] <- uniqueN(ia[keep])
      peak_count[[key]][i, j] <- uniqueN(ib[keep])
    }

    rm(a, b, hits, ia, ib, overlap_bp, keep)
  }
}

stopifnot(all(diag(peak_count[["1"]]) == peak_total),
          all(peak_count[["1"]] >= peak_count[["10"]]),
          all(peak_count[["10"]] >= peak_count[["50"]]))


# 4. Base overlap
# 每个数据集分别取基因组覆盖并集，每个碱基只计一次。
# 分子为两个并集的交集长度，分母为列数据集的并集长度。

merged <- lapply(peaks, function(x) reduce(x, ignore.strand = TRUE))
rm(peaks)
invisible(gc())

bp_length <- function(x) sum(as.numeric(width(x)))

base_total <- vapply(merged, bp_length, numeric(1))
base_count <- empty_matrix
diag(base_count) <- base_total

for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {
    message("Base overlap    ", datasets[i], " / ", datasets[j])

    common <- GenomicRanges::intersect(merged[[i]], merged[[j]],
                                       ignore.strand = TRUE)
    shared_bp <- bp_length(common)

    base_count[i, j] <- shared_bp
    base_count[j, i] <- shared_bp
  }
}

rm(merged, common)
invisible(gc())


# 5. 保存总量、重叠数量矩阵和比例矩阵
# 每个矩阵的 CSV 第一列是行数据集名称，后面五列的顺序与柱状图一致。

stopifnot(isSymmetric(base_count), all(diag(base_count) == base_total),
          all(base_total <= raw_bp))

# Raw_bp 为未合并的长度总和，Covered_bp 为并集长度，也是 base 图的分母。
# Shorter_than_* 为未达到相应阈值的区间数，这些区间仍在 peak 图的分母中。
totals <- data.table(
  Dataset = datasets,
  Peak_count = as.numeric(peak_total),
  Covered_bp = as.numeric(base_total),
  Raw_bp = as.numeric(raw_bp),
  Redundant_bp = as.numeric(raw_bp - base_total),
  Shorter_than_10bp = as.numeric(peak_total - diag(peak_count[["10"]])),
  Shorter_than_50bp = as.numeric(peak_total - diag(peak_count[["50"]]))
)
print(totals)

fwrite(totals, "Overlap_totals.csv")

save_matrix <- function(m, filename) {
  fwrite(as.data.table(m, keep.rownames = "Row_dataset"), filename)
}

get_proportion <- function(counts, denominator, prefix) {
  stopifnot(identical(colnames(counts), names(denominator)), all(denominator > 0))
  proportion <- sweep(counts, 2, denominator, "/")
  stopifnot(all(is.finite(proportion)), all(proportion >= 0 & proportion <= 1))

  save_matrix(counts, paste0(prefix, "_counts.csv"))
  save_matrix(proportion, paste0(prefix, "_proportions.csv"))
  proportion
}

peak_prop <- list()
for (bp in thresholds) {
  key <- as.character(bp)
  peak_prop[[key]] <- get_proportion(peak_count[[key]], peak_total,
                                     paste0("Peak_overlap_", bp, "bp"))
}

base_prop <- get_proportion(base_count, base_total, "Base_overlap")


# 6. 绘制上方柱状图和下方热图，两者共用五列的中心位置
# 画布宽 126 mm、高 172 mm。左侧也保留行名，方便识别比较方向。

draw_overlap <- function(prop, total, bp = NULL) {
  par(mar = rep(0, 4), family = "sans", ps = 9, xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = c(0, 126), ylim = c(0, 172), asp = 1)

  if (is.null(bp)) {
    tag <- base_tag
    heading <- "Base-pair overlap"
    axis_text <- expression("Covered bases (" * "\u00d7" * 10^8 * ")")
    heights <- total / 1e8
    step <- 1
    y_max <- max(8, ceiling(max(heights)))
    note <- "Fraction of bases in each column covered by the row dataset"
  } else {
    tag <- peak_tags[[as.character(bp)]]
    heading <- paste0("Peak overlap (\u2265", bp, " bp)")
    axis_text <- expression("Peak count (" * "\u00d7" * 10^5 * ")")
    heights <- total / 1e5
    step <- 5
    y_max <- max(40, ceiling(max(heights) / step) * step)
    note <- "Fraction of intervals in each column overlapping the row dataset"
  }

  x0 <- 32
  side <- 15
  xc <- x0 + (seq_len(n) - 0.5) * side
  yc <- 40 + (n - seq_len(n) + 0.5) * side
  text(5, 166, tag, cex = 1.65, font = 2)
  text(mean(xc), 166, heading, cex = 1.15, font = 2)

  # 总量柱状图。柱内数字为实际数量。
  bottom <- 121
  top <- 159
  ticks <- seq(0, y_max, step)
  yt <- bottom + ticks / y_max * (top - bottom)
  segments(x0, bottom, x0, top, lwd = 1)
  segments(x0 - 1.2, yt, x0, yt, lwd = 0.8)
  text(x0 - 2.2, yt, ticks, adj = c(1, 0.5), cex = 0.92)
  text(18, (bottom + top) / 2, axis_text, srt = 90, cex = 1)

  rect(xc - 6.2, bottom, xc + 6.2, bottom + heights / y_max * (top - bottom),
       col = "#B6B8BC", border = NA)
  text(xc, bottom + 1.1, format(total, big.mark = ",", scientific = FALSE, trim = TRUE),
       srt = 90, adj = c(0, 0.5), cex = 0.88)

  # 比例热图。从上到下的行顺序与从左到右的列顺序相同。
  palette <- colorRampPalette(c("#FFFFFF", "#0096B9"))(1001)
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      p <- prop[i, j]
      colour <- palette[1 + round(1000 * p)]
      rect(xc[j] - side/2, yc[i] - side/2, xc[j] + side/2, yc[i] + side/2,
           col = colour, border = "#23272B", lwd = 0.7)
      label <- sprintf("%.2f", p)
      if (p > 0 && p < 0.005) label <- "<0.01"
      if (p >= 0.995 && p < 1) label <- ">0.99"
      if (p == 1) label <- "1"
      text(xc[j], yc[i], label, cex = 1.08)
    }
  }

  text(x0 - 1.8, yc, datasets, adj = c(1, 0.5), cex = 0.82)
  text(xc, 38.2, datasets, srt = 90, adj = c(1, 0.5), cex = 0.90)

  # 共用 0 到 1 的色标
  y <- seq(54, 101, length.out = 201)
  rect(110.5, y[-201], 114, y[-1],
       col = palette[round(seq(1, 1001, length.out = 200))], border = NA)
  rect(110.5, 54, 114, 101, border = "#23272B", lwd = 0.6)
  text(115.2, c(54, 101), c("0", "1"), adj = c(0, 0.5), cex = 0.82)
  text(120.2, 77.5, "Proportion overlapping", srt = 90, cex = 0.90)
  text(63, 4.5, note, cex = 0.84)
}


# 7. 分别保存三张 peak 图和一张 base 图

save_overlap <- function(prefix, prop, total, bp = NULL) {
  draw_and_close <- function() {
    device <- dev.cur()
    on.exit(dev.off(device), add = TRUE)
    draw_overlap(prop, total, bp)
  }

  cairo_pdf(paste0(prefix, ".pdf"), width = 126/25.4, height = 172/25.4,
            bg = "white", family = "sans")
  draw_and_close()

  ragg::agg_png(paste0(prefix, ".png"), width = 126, height = 172,
                units = "mm", res = 600, background = "white")
  draw_and_close()
}

for (bp in thresholds) {
  save_overlap(paste0("Peak_overlap_", bp, "bp"),
               peak_prop[[as.character(bp)]], peak_total, bp)
}

save_overlap("Base_overlap", base_prop, base_total)

message("全部图片和统计结果已保存到 ", output)
