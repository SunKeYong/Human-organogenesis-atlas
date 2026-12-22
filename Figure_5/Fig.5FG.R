# Fig. 5F、5G 和 Evolution clade 富集热图
# 仅校正 GC，
#
rm(list = ls(all.names = TRUE))
Sys.umask("022")

library(SummarizedExperiment)
library(Matrix)
library(data.table)
library(grid)
library(ggplot2)
library(ggrepel)
library(patchwork)

# 1. 设置路径，所有结果直接保存在 Ckeck_list13
project <- "/home/sunkeyong/Human_em/Process_data_for_publish"
input <- file.path(project, "Files")
output <- file.path(project, "Ckeck_list13")

dir.create(output, recursive = TRUE, showWarnings = FALSE)
setwd(output)

# 2. 读取三个文件
tf <- fread(file.path(input, "Fig5F_TF_family_794.csv"), na.strings = NULL)
motif <- readRDS(file.path(input, "Fig5F_Motif-Matches-In-Peaks.rds"))

peak <- fread(
  file.path(input, "HE_Peak_anno_meta.csv"),
  select = c("chr", "start", "end", "Evolutionary_distance",
             "Gini_score", "Fig4B_Evolution clade")
)

# 3. 按坐标对齐 cCRE，按原始 motif 名称匹配 TF
gr <- rowRanges(motif)
M <- assay(motif, "matches", withDimnames = FALSE)

# GRanges 起点为 1-based，CSV 起点为 0-based
rds_id <- paste(seqnames(gr), start(gr) - 1L, end(gr), sep = "_")
csv_id <- paste(peak$chr, peak$start, peak$end, sep = "_")
idx <- match(rds_id, csv_id)

stopifnot(nrow(M) == nrow(peak), !anyNA(idx),
          !anyDuplicated(csv_id), !anyDuplicated(idx))
peak <- peak[idx]

j <- match(tf$raw_id, colnames(motif))
stopifnot(nrow(tf) == 794, !anyDuplicated(tf$TF),
          !anyNA(j), !anyDuplicated(j), all(j == tf$index),
          !any(tf$TF %in% paste0("TFDP", 1:3)),
          setequal(tf[Family == "E2F", TF], paste0("E2F", 1:8)))

# 4. 计算 GC 含量，扣除 N，每 2 个百分点分一层
bp <- width(gr)
gc_count <- round(gr$GC * bp)
n_count <- round(gr$N * bp)

stopifnot(all(bp > n_count), all(is.finite(peak$Evolutionary_distance)),
          all(is.finite(peak$Gini_score)))
peak[, GC := gc_count / (bp - n_count)]
peak[, GC_bin := floor(GC * 50)]

# 每个 cCRE 的原始值减去所在 GC 层的平均值
peak[, distance_dev := Evolutionary_distance - mean(Evolutionary_distance), by = GC_bin]
peak[, gini_dev := Gini_score - mean(Gini_score), by = GC_bin]

gc_summary <- peak[, .(
  n_cCRE = .N,
  mean_distance = mean(Evolutionary_distance),
  mean_Gini = mean(Gini_score),
  check_distance = mean(distance_dev), check_Gini = mean(gini_dev),
  lower_GC = GC_bin / 50, upper_GC = (GC_bin + 1) / 50
), by = GC_bin][order(GC_bin)]

fwrite(gc_summary, "GC_bins.csv")

# 5. Fig. F，每个 TF 一行
# M 的行是 cCRE，列是 motif。利用稀疏矩阵计算每列命中峰的均值。
n_hit <- Matrix::colSums(M)[j]
stopifnot(all(n_hit > 0))

motif_mean <- function(x) {
  total <- as.numeric(Matrix::crossprod(M, as.matrix(x)))
  total[j] / n_hit
}

Fdata <- tf[, .(TF, Family, Subgroup, PWM_ID, evidence, index, raw_id)]
Fdata[, n_cCRE := as.integer(n_hit)]
Fdata[, mean_GC := motif_mean(peak$GC)]
Fdata[, distance_dev := motif_mean(peak$distance_dev)]
Fdata[, gini_dev := motif_mean(peak$gini_dev)]

fwrite(Fdata, "Fig5F_TF_GC.csv")

# 6. Fig. G，每个组内的 TF 等权
groups <- Fdata[, .(
  n_TF = .N,
  n_PWM = uniqueN(PWM_ID),
  distance_dev = mean(distance_dev),
  gini_dev = mean(gini_dev),
  members = paste(sort(TF), collapse = "|")
), by = Family]

groups[, Main := n_TF >= 3 & n_PWM >= 2]
setorder(groups, -distance_dev)
Gdata <- groups[Main == TRUE]

stopifnot(nrow(groups) == 74, nrow(Gdata) == 43, sum(Gdata$n_TF) == 758)
fwrite(groups, "TF_family_summary.csv")
fwrite(Gdata, "Fig5G_family_GC.csv")

rho_F <- cor(Fdata$distance_dev, Fdata$gini_dev, method = "spearman")
rho_G <- cor(Gdata$distance_dev, Gdata$gini_dev, method = "spearman")

fwrite(data.table(
  panel = c("F", "G"),
  points = c(nrow(Fdata), nrow(Gdata)),
  Spearman_rho = c(rho_F, rho_G)
), "Correlations.csv")

# 7. 按 Fig. 4B 的顺序排列 14 个进化类别
clades <- c(
  "Highly_conserved",
  "Primate_evolving",
  "Primate_specific",
  "Anthropoid_evolving",
  "Anthropoid_evolving_nonprimate_depleted",
  "Anthropoid_specific",
  "Catarrhine_evolving",
  "Catarrhine_evolving_nonprimate_depleted",
  "Catarrhine_evolving_nonanthropoid_depleted",
  "Catarrhine_specific",
  "Apes_evolving",
  "Apes_evolving_nonanthropoid_depleted",
  "Apes_evolving_noncatarrhine_depleted",
  "Apes_specific"
)

# Other 只纳入背景
clade <- factor(peak[["Fig4B_Evolution clade"]], levels = c(clades, "Other"))
bin <- factor(peak$GC_bin)
stopifnot(!anyNA(clade), !anyNA(bin), all(table(clade) > 0))

fwrite(data.table(ID = 1:15, Clade = levels(clade), cCRE = as.numeric(table(clade))),
       "Clade_counts_GC.csv")

# 热图行顺序沿用组内未校正的平均进化距离
tf[, raw_distance := motif_mean(peak$Evolutionary_distance)]
row_order <- tf[, .(avg = mean(raw_distance)), by = Family]
setorder(row_order, -avg, Family)
show_groups <- row_order[Family %in% Gdata$Family, Family]

# 8. GC 分层富集分析
# N 为每层的全部 cCRE 数，n 的每列为该层中一个 clade 的 cCRE 数
N <- as.numeric(table(bin))
n <- table(bin, clade)[, clades, drop = FALSE]
result <- list()

for (fam in row_order$Family) {

  # 同组任意一个 motif 命中就计一次
  cols <- j[tf$Family == fam]
  hit <- Matrix::rowSums(M[, cols, drop = FALSE]) > 0

  # 实际命中数和按 GC 分层计算的期望命中数
  observed <- as.numeric(table(clade[hit])[clades])
  rate <- as.numeric(table(bin[hit])) / N
  expected <- colSums(n * rate)

  # 固定边际超几何方差和双侧检验
  variance <- colSums(n * (N - n) * rate * (1 - rate) / pmax(N - 1, 1))
  stopifnot(all(expected > 0), all(variance > 0), all(observed > 0))
  z <- (observed - expected) / sqrt(variance)

  result[[fam]] <- data.table(
    Family = fam, n_TF = length(cols), Main = fam %in% show_groups,
    clade_id = 1:14, Clade = clades, Clade_cCRE = colSums(n),
    All_cCRE = nrow(peak), Family_cCRE = sum(hit),
    Observed = observed, Expected = expected,
    Fold_enrichment = observed / expected,
    Log2_enrichment = log2(observed / expected),
    Variance = variance, Coverage = colSums(n * (n < N)) / colSums(n),
    Z = z, P_value = 2 * pnorm(-abs(z)),
    log10_P = (log(2) + pnorm(-abs(z), log.p = TRUE)) / log(10)
  )
}

# 9. 对全部 74 × 14 项检验校正 FDR，再取主图的 43 组
res <- rbindlist(result)
res[, FDR := p.adjust(P_value, method = "BH")]
res[, Stars := fcase(
  FDR < 0.0001, "***",
  FDR < 0.001,  "**",
  FDR < 0.01,   "*",
  default = ""
)]

res[, FDR_band := fcase(
  Stars == "***", "FDR < 0.0001",
  Stars == "**",  "0.0001 <= FDR < 0.001",
  Stars == "*",   "0.001 <= FDR < 0.01",
  default = "FDR >= 0.01"
)]
res[, Direction := fcase(
  FDR >= 0.01, "NS",
  Fold_enrichment > 1, "Enriched",
  default = "Depleted"
)]

main <- res[Main == TRUE]
stopifnot(nrow(res) == 1036, nrow(main) == 602)

fwrite(res, "Enrichment_all_GC.csv")
fwrite(main, "Enrichment_main_GC_FDR_levels.csv")

summary_fdr <- main[, .(
  Cells = .N,
  Above_expected = sum(Observed > Expected),
  Below_expected = sum(Observed < Expected)
), by = .(Stars, FDR_band)]

summary_fdr <- summary_fdr[match(c("*", "**", "***", ""), Stars)]
fwrite(summary_fdr, "FDR_levels_summary_GC.csv")

# 三个矩阵与热图的行列顺序一致
save_matrix <- function(column, filename) {
  mat <- dcast(main, Family ~ Clade, value.var = column)
  setcolorder(mat, c("Family", clades))
  mat <- mat[match(show_groups, mat$Family)]
  fwrite(mat, filename)
}

save_matrix("Log2_enrichment", "Matrix_Log2_enrichment_GC.csv")
save_matrix("FDR", "Matrix_FDR_GC.csv")
save_matrix("Stars", "Matrix_FDR_stars_GC.csv")

rm(motif, M, gr, peak, rds_id, csv_id, result)
invisible(gc())

# 10. F 和 G 使用同一套颜色
pal <- c(
  "Homeodomain" = "#00877E", "C2H2 ZF" = "#CA841D", "bHLH" = "#526ABB",
  "bZIP" = "#8E70BE", "Nuclear receptor" = "#A24C76", "GATA" = "#C44536",
  "AP-2" = "#E67449", "IRF" = "#1384BC", "MADS box" = "#637E2B",
  "E2F" = "#20355F", "Remaining TFs" = "#909AA5"
)

colour_group <- function(x) {
  x[grepl("^HD[-:]", x)] <- "Homeodomain"
  x[!x %in% names(pal)] <- "Remaining TFs"
  factor(x, levels = names(pal))
}

Fplot <- copy(Fdata)
Gplot <- copy(Gdata)
Fplot[, group := colour_group(Family)]
Gplot[, group := colour_group(Family)]

# 11. 要标注的 TF。SP5 和 SP6 坐标相同，共用一个标签
label_tf <- c(
  "PITX2", "ZNF32", "FOXL1", "MYPOP", "BPTF", "IRF6", "SP5", "EPAS1",
  "ZBTB33", "SPIC", "SPIB", "GATA1", "ELF5", "GRHL1", "PAX4", "NRF1",
  "CTCFL", "CTCF", "ZBTB14", "SMAD5", "MBD2", "DNMT1", "HNF1B", "NFYA",
  paste0("E2F", 1:8)
)

Fplot[, label := ifelse(TF %in% label_tf, TF, "")]
Fplot[TF == "SP5", label := "SP5/6"]
fwrite(Fplot[label != "", .(TF, label, Family, PWM_ID, n_cCRE, distance_dev, gini_dev)],
       "Fig5F_highlights.csv")

# 灰色点先画，E2F 最后画
Fplot[, draw_last := Family == "E2F"]
setorder(Fplot, draw_last, -group, TF)

# G 图的 43 个组全部标名
Gplot[, label := Family]
Gplot[Family == "HD-PRD (non-PAX)", label := "HD-PRD"]
Gplot[Family == "NF-Y complex", label := "NF-Y"]
Gplot[Family == "ARID/BRIGHT", label := "ARID"]
setorder(Gplot, -n_TF)

# 12. 两张散点图共用坐标轴和标签样式
scatter <- function(d, tag, title) {
  ggplot(d, aes(distance_dev, gini_dev)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey65", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey65", linewidth = 0.3) +
    labs(tag = tag, title = title,
         x = "Mean deviation in evolutionary distance",
         y = "Mean deviation in cell-type specificity (Gini)") +
    theme_classic(base_size = 9, base_family = "Helvetica") +
    theme(legend.position = "bottom", legend.text = element_text(size = 7),
          plot.title = element_text(size = 9), plot.tag = element_text(size = 12))
}

labels_auto <- geom_text_repel(
  aes(label = label), seed = 12, size = 2.4, colour = "grey15",
  box.padding = 0.35, min.segment.length = 0, segment.colour = "grey55",
  segment.size = 0.25, max.overlaps = Inf, max.time = Inf, max.iter = 5000
)

# 13. Fig. F
title_F <- sprintf("GC-adjusted TF motifs (n = %d)    Spearman rho = %.3f", nrow(Fplot), rho_F)

F_base <- scatter(Fplot, "F", title_F) +
  geom_point(aes(colour = group), size = 1.3, alpha = 0.8) +
  scale_colour_manual(values = pal, name = NULL) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))
pF <- F_base + labels_auto

# 14. Fig. G 和 F、G 拼图
title_G <- sprintf("GC-adjusted TF groups (n = %d)    Spearman rho = %.3f", nrow(Gplot), rho_G)

G_base <- scatter(Gplot, "G", title_G) +
  geom_point(aes(fill = group, size = n_TF), shape = 21, colour = "white", stroke = 0.2) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_size_area(name = "TFs", max_size = 5, breaks = c(5, 25, 75, 135))
pG <- G_base + labels_auto

# 标签位置只用于拼图，不移动数据点
atF <- fread(text="TF|lx|ly|left
PITX2|-0.109|0.0036|0
ZNF32|-0.097|-0.0075|1
FOXL1|-0.09|-0.0149|1
MYPOP|-0.094|-0.012|1
BPTF|-0.081|0.00147|1
IRF6|-0.074|0.0104|1
SP5|-0.063|-0.0166|1
EPAS1|-0.051|-0.0139|0
ZBTB33|-0.049|-0.029|1
SPIC|-0.047|0.0154|1
SPIB|-0.042|0.0221|1
GATA1|-0.026|0.0183|1
ELF5|0.003|0.019|0
GRHL1|0.006|0.0155|0
PAX4|0.068|0.011|1
NRF1|-0.035|-0.0337|1
CTCFL|-0.029|-0.039|1
CTCF|0.003|-0.0413|0
ZBTB14|0.005|-0.0329|0
SMAD5|0.028|-0.04|0
E2F5|0.059|-0.0356|0
E2F1|0.054|-0.023|0
MBD2|0.031|-0.0263|0
DNMT1|0.051|-0.0148|0
HNF1B|0.019|0.0116|0
NFYA|0.013|-0.014|0
E2F2|-0.019|-0.028|1
E2F3|0.036|-0.012|0
E2F4|-0.0095|-0.0206|1
E2F6|-0.016|-0.0149|1
E2F7|0.053|-0.0053|0
E2F8|0.044|0.0152|0", sep="|")
atG <- fread(text="Family|lx|ly|left
AP-2|-0.020306|0.005904|1
ARID/BRIGHT|-0.02|-0.00571|1
bHLH|-0.024118|0.0016|1
bZIP|-0.002423|0.0025|1
HD-ZF|-0.00125|0.00158|1
C2H2 ZF|-0.023|-0.00208|1
NF-Y complex|0.004|-0.00859|0
CSD|-0.001|-0.00635|1
HD-CUT|-0.033|0.00093|1
CxxC|0.021|-0.0081|0
DM|-0.028906|-0.003818|1
E2F|0.0295|-0.01355|0
ETS|-0.004367|0.007245|1
Forkhead|-0.03|-0.00103|1
GATA|-0.016007|0.009077|1
CP2|0.00675|0.00485|1
HD-PRD (non-PAX)|0.0304|-0.00085|0
HD-HOXL|0.025063|0.002419|0
HD-NKL|0.032684|0.000669|0
HD-LIM|0.039839|0.003894|0
HD-SINE|0.02223|-0.004714|0
HD-TALE|0.014727|-0.003271|0
HD-HNF|-0.011634|0.00332|1
HD-POU|0.015028|-0.00226|0
PAX|0.012041|0.002868|0
HSF|0.0016|-0.00443|0
IRF|-0.024562|0.004683|1
MADS box|-0.037419|0.003497|0
Myb/SANT|-0.010001|-0.008371|1
Nuclear receptor|-0.016237|0.00706|1
p53|-0.0334|0.00875|1
NFAT|0.0288|0.00468|0
NF-kB/REL|0.0071|0.00859|0
RFX|0.0304|-0.00218|0
Runt|-0.0085|0.00938|0
SAND|-0.017881|-0.007342|1
SMAD|0.013|-0.00526|0
SOX/SRY|0.00108|-0.00156|0
TCF/LEF|0.019966|0.005673|0
STAT|0.0104|0.00642|0
T-box|-0.0121|-0.00262|1
TEAD|-0.009461|0.004725|1
NFI|0.036|0.0071|0", sep="|")

place_labels <- function(data, positions, field, gap) {
  a <- merge(data, positions, by=field)
  stopifnot(nrow(a) == nrow(positions))
  a[, tx := lx + ifelse(left == 1, -gap, gap)]
  list(
    geom_segment(data=a, aes(xend=lx, yend=ly), colour="grey55", linewidth=.2),
    geom_text(data=a, aes(x=tx, y=ly, label=label, hjust=left),
              size=2.4, colour="grey15", family="Helvetica")
  )
}

F_combined <- F_base + place_labels(Fplot, atF, "TF", .002) +
  coord_cartesian(xlim=c(-.125, .090),ylim=c(-.045, .025),expand=FALSE)
G_combined <- G_base + place_labels(Gplot, atG, "Family", .0008) +
  coord_cartesian(xlim=c(-.052, .052),ylim=c(-.015, .0105),expand=FALSE) +
  guides(size=guide_legend(override.aes=list(fill="white",colour="grey30",stroke=.5)))

pFG <- wrap_plots(F_combined, G_combined, ncol=2, guides="collect") &
  theme(legend.position="bottom", aspect.ratio=1, plot.background=element_blank())

# 15. 热图按组内平均原始进化距离排序。每一格只标注最严格的星号等级。
hm_pal <- c(NFI="#00766E", GATA="#BE451E", E2F="#215EB2", CTCF="#913B8C")
stopifnot(all(main$Observed > 0), all(main$Expected > 0), all(is.finite(main$Log2_enrichment)),
          nrow(main)==43*14, setequal(show_groups,Gdata$Family),all(main[Family=="E2F",n_TF]==8L))
font <- "Helvetica"
pt <- 72.27 / 25.4
# 第一行按演化谱系分组。数字与 Fig.4B 的列号一致
hd <- data.table(left=c(.5,1.5,3.5,6.5,10.5),right=c(1.5,3.5,6.5,10.5,14.5),
                 group=c("Highly","Primates","Anthropoids","Catarrhines","Apes"))
cols <- data.table(id=1:14,
  kind=c("conserved","Evolving","Specific","Evolving","Evolving\nNP","Specific",
         "Evolving","Evolving\nNP","Evolving\nNA","Specific",
         "Evolving","Evolving\nNA","Evolving\nNC","Specific"))

# 16. 绘制富集热图
draw_heat <- function(d) {
  order_names <- show_groups
  limit <- 1
  title <- "GC-adjusted TF motif enrichment across evolutionary clades"
  m <- length(order_names)
  d <- copy(d)
  d[,y:=m+1-match(Family,order_names)]
  stopifnot(nrow(d)==14*m,!anyNA(d$y),max(abs(d$Log2_enrichment))<=limit)
  rn <- unique(d[,.(Family,y,n_TF)])
  rn[,ink := ifelse(Family %in% names(hm_pal),hm_pal[Family],"#152D40")]
  rn[,face := ifelse(Family %in% names(hm_pal),"bold","plain")]
  mark <- d[Stars != ""]
  mark[,ink:=ifelse(abs(Log2_enrichment)/limit>.62,"white","#20303C")]
  gaps <- data.table(x=c(1.5,3.5,6.5,10.5))
  max_text <- 7
  note <- "BH FDR      * < 0.01          ** < 0.001          *** < 0.0001\n"
  cols[, heading := sub("\\n.*", "", kind)]
  cols[, suffix := ifelse(grepl("\\n",kind),sub(".*\\n","",kind),"")]
  p <- ggplot() +
    geom_tile(data=d,aes(x=clade_id,y=y,fill=Log2_enrichment),
              width=.988,height=.97) +
    geom_segment(data=gaps,aes(x=x,xend=x),y=.5,yend=m+.5,linewidth=.29,colour="#617383") +
    geom_text(data=rn,aes(y=y,label=Family,colour=ink,fontface=face),x=-.50,hjust=1,family=font,
              size=max_text/pt) +
    geom_text(data=rn,aes(y=y,label=n_TF),x=.00,hjust=.5,family=font,
              size=(max_text-.4)/pt,colour="#496376") +
    annotate("text",x=-.50,y=m+1.20,hjust=1,label="TF group",family=font,fontface="bold",
             colour="#1C3549",size=7.2/pt) +
    annotate("text",x=.00,y=m+1.20,label="TFs",family=font,fontface="bold",
             colour="#1C3549",size=6.6/pt) +
    geom_text(data=hd,aes(x=(left+right)/2,label=group),y=m+4.0,
              family=font,fontface="bold",size=7.5/pt,colour="#152D40") +
    geom_segment(data=hd,aes(x=left+.03,xend=right-.03),y=m+3.41,yend=m+3.41,
                 linewidth=.39,colour="#456177") +
    geom_text(data=cols,aes(x=id,label=heading),y=m+2.82,
              size=6/pt,family=font,colour="#152D40") +
    geom_text(data=cols[suffix!=""],aes(x=id,label=suffix),y=m+2.08,
              size=6/pt,family=font,colour="#152D40") +
    geom_text(data=cols,aes(x=id,label=id),y=m+1.16,
              family=font,fontface="bold",size=6.4/pt,colour="#3E5A72") +
    scale_fill_gradientn(colours=c("#17487E","#5096BF","#B5D6E8","#FAFAF8","#F6C1AA","#DC7057","#94263B"),
                         values=c(0,.23,.40,.50,.60,.77,1),limits=c(-limit,limit),
                         breaks=seq(-limit,limit,length.out=5),
                         name="log2 (observed / expected)",guide=guide_colorbar(
                            title.position="left",barwidth=unit(47,"mm"),barheight=unit(2.8,"mm"),
                            ticks.colour="#66727C",frame.colour="#788692",frame.linewidth=.25)) +
    coord_cartesian(xlim=c(-3.30,14.55),ylim=c(.40,m+4.55),expand=FALSE,clip="off") +
    labs(title=title,caption=paste0(note,"NP, non-primate depleted.   NA, non-anthropoid depleted.   NC, non-catarrhine depleted.")) +
    theme_void(base_family=font,base_size=7) +
    theme(plot.title=element_text(size=9.2,face="bold",colour="#102C41",margin=margin(b=6)),
          plot.caption=element_text(size=6.8,hjust=.5,lineheight=1.28,colour="#253E53",margin=margin(t=4)),
          plot.margin=margin(8,8,7,8),legend.position="bottom",
          legend.title=element_text(size=7,margin=margin(r=6)),legend.text=element_text(size=6.5),
          legend.margin=margin(t=4,b=0),legend.box.spacing=unit(0,"pt"))
  p + geom_text(data = mark, aes(x = clade_id, y = y, label = Stars, colour = ink),
                size = 7.4 / pt, vjust = .79, fontface = "bold", family = font,
                show.legend = FALSE) + scale_colour_identity()
}
pH <- draw_heat(main)


# 17. 保存图片。宽度和高度均以英寸为单位
save_figure <- function(plot, name, w, h, embed_fonts = FALSE) {
  # 默认保留独立的 PDF 文字对象，便于后续编辑
  if (embed_fonts) {
    ggsave(paste0(name, ".pdf"), plot, width = w, height = h,
           device = grDevices::cairo_pdf, family = "Helvetica")
  } else {
    ggsave(paste0(name, ".pdf"), plot, width = w, height = h,
           family = "Helvetica", useDingbats = FALSE)
  }
  ggsave(paste0(name, ".png"), plot, width = w, height = h, dpi = 600, bg = "white")
  ggsave(paste0(name, ".tiff"), plot, width = w, height = h, dpi = 600,
         compression = "lzw", bg = "white")
  ggsave(paste0(name, "_preview.png"), plot, width = w, height = h, dpi = 300, bg = "white")
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(paste0(name, ".svg"), width = w, height = h)
    print(plot)
    dev.off()
  }
}

save_figure(pF, "Fig5F_GC", 6, 5.5)
save_figure(pG, "Fig5G_GC", 6, 5.5)
save_figure(pFG, "Fig5FG_GC", 11, 6.5)
# 热图宽 178 mm，高 207 mm
save_figure(pH, "Evolution_clade_FDR_levels_GC", 178/25.4, 207/25.4)

message("所有结果已保存到 ", output)
