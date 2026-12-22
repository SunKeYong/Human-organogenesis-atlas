# ============================================================
# Apes_specific peaks GREAT GO Biological Process enrichment
# ============================================================

# 1. 加载需要的包
# ------------------------------------------------------------

Sys.umask("022")

library(data.table)
library(GenomicRanges)
library(rGREAT)
library(ggplot2)
library(stringr)

setwd("/home/sunkeyong/Human_em/Process_data_for_publish/Ckeck_list2")


# 2. 读取 peak 注释信息
# ------------------------------------------------------------
peak_meta <- fread(
  "../Files/HE_Peak_anno_meta.csv",
  select = c("chr",
             "start",
             "end",
             "Fig4B_Evolution clade"),
  data.table = FALSE
)
colnames(peak_meta) <- c("chr", "start", "end", "clade")
head(peak_meta)
dim(peak_meta)
table(peak_meta$clade)


# 3. 提取 Apes_specific peaks
# ------------------------------------------------------------
apes_peak <- subset(
  peak_meta,
  clade == "Apes_specific"
)
head(apes_peak)
dim(apes_peak)

# 4. 转换为 GRanges 对象
# ------------------------------------------------------------
# Apes_specific peaks
# 将 start 加 1，恢复之前 GREAT 分析使用的坐标
gr_apes <- GRanges(
  seqnames = apes_peak$chr,
  ranges = IRanges(
    start = apes_peak$start + 1L,
    end = apes_peak$end
  )
)
gr_apes


# 全部 peaks 作为背景
gr_background <- GRanges(
  seqnames = peak_meta$chr,
  ranges = IRanges(
    start = peak_meta$start + 1L,
    end = peak_meta$end
  )
)
gr_background

# 查看 peak 数量
length(gr_apes)
length(gr_background)


# 5. GREAT GO Biological Process 富集分析
# ------------------------------------------------------------
res_apes <- great(
  gr_apes,
  "GO:BP",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",
  background = gr_background
)


# 提取富集结果
bp <- as.data.frame(getEnrichmentTable(res_apes))
head(bp)
dim(bp)
colnames(bp)

# 保存原始富集结果

write.csv(
  bp,
  "GREAT_BP_Apes_specific.csv",
  row.names = FALSE
)

# 6. 重新计算 Region P value 和 FDR
# ------------------------------------------------------------

# 原始结果中部分非常显著的 P value 为 0
# 使用二项分布上尾概率重新计算

n_est <- with(
  bp,
  observed_region_hits / (fold_enrichment * genome_fraction)
)
n_peak <- round(median(n_est[is.finite(n_est)]))
n_peak


# 重新计算 Region P value
bp$region_p <- pbinom(
  q = bp$observed_region_hits - 1,
  size = n_peak,
  prob = bp$genome_fraction,
  lower.tail = FALSE
)

# 对全部 GO BP 条目进行 BH 校正
bp$region_fdr <- p.adjust(
  bp$region_p,
  method = "BH"
)

# 计算绘图使用的 -log10(FDR)
stopifnot(all(bp$region_fdr > 0))
bp$score <- -log10(bp$region_fdr)
head(bp)


# 7. 筛选 Region 显著正向富集的 GO BP 条目
# ------------------------------------------------------------
bp_sig <- subset(
  bp,
  region_fdr < 0.05 &
  fold_enrichment > 1
)


# 按照显著性排序
bp_sig <- bp_sig[
  order(bp_sig$region_fdr,
        bp_sig$region_p,
        -bp_sig$fold_enrichment,
        bp_sig$id),
]
rownames(bp_sig) <- NULL
bp_sig$region_rank <- seq_len(nrow(bp_sig))
nrow(bp_sig)
head(bp_sig)


# 8. 标记同时通过 Gene 检验的 GO BP 条目
# ------------------------------------------------------------
bp_sig$gene_sig <- with(
  bp_sig,
  !is.na(p_adjust_hyper) &
  !is.na(fold_enrichment_hyper) &
  p_adjust_hyper < 0.05 &
  fold_enrichment_hyper > 1
)
table(bp_sig$gene_sig)


# 添加绘图分组信息
bp_sig$group <- ifelse(
  bp_sig$gene_sig,
  "Region + gene",
  "Region only"
)
table(bp_sig$group)


# 9. 提取 Top 20、Top 100 和双显著条目
# -----------------------------------------------------------
bp_top20 <- head(bp_sig, 20)
bp_top100 <- head(bp_sig, 100)
bp_both <- subset(bp_sig, gene_sig)

# 查看数量
nrow(bp_top20)
nrow(bp_top100)
nrow(bp_both)

# 查看双显著条目
bp_both[, c("id",
            "description",
            "fold_enrichment",
            "region_fdr",
            "fold_enrichment_hyper",
            "p_adjust_hyper")]

# 10. 保存整理后的富集结果
# ------------------------------------------------------------
write.csv(
  bp_sig,
  "GREAT_BP_Apes_specific_significant.csv",
  row.names = FALSE
)
write.csv(
  bp_top20,
  "GREAT_BP_Apes_specific_Top20.csv",
  row.names = FALSE
)
write.csv(
  bp_top100,
  "GREAT_BP_Apes_specific_Top100.csv",
  row.names = FALSE
)
write.csv(
  bp_both,
  "GREAT_BP_Apes_specific_Region_and_gene.csv",
  row.names = FALSE
)

# ============================================================
# Top 20 GO BP barplot
# ============================================================

# 11. 整理 Top 20 绘图数据
# ------------------------------------------------------------
# 双显著条目添加星号
bp_top20$label <- ifelse(
  bp_top20$gene_sig,
  paste0(bp_top20$description, " *"),
  bp_top20$description
)

# 较长的 GO 名称自动换行
bp_top20$label <- str_wrap(
  bp_top20$label,
  width = 48
)

# 设置 GO 条目的绘图顺序
bp_top20$GO <- factor(
  bp_top20$id,
  levels = rev(bp_top20$id)
)

# 12. 绘制 Top 20 barplot
# ------------------------------------------------------------
p_top20 <- ggplot(
  bp_top20,
  aes(x = score, y = GO, fill = group)
) +

  geom_col(
    width = 0.72
  ) +

  geom_text(
    aes(label = sprintf("%.1f", score)),
    hjust = -0.18,
    size = 3,
    show.legend = FALSE
  ) +

  scale_y_discrete(
    labels = setNames(bp_top20$label, bp_top20$id)
  ) +

  scale_x_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +

  scale_fill_manual(
    values = c(
      "Region + gene" = "#236D85",
      "Region only" = "#A8B7C4"
    )
  ) +

  labs(
    title = "GO Biological Process enrichment of putative ape-specific peaks",
    subtitle = "Top 20 terms ranked by region-based BH-FDR",
    x = expression(-log[10]("Region BH-FDR")),
    y = NULL,
    fill = NULL,
    caption = "* Also significant in the gene-based test"
  ) +

  theme_classic(base_size = 11) +

  theme(
    axis.text.y = element_text(
      size = 9,
      color = "black",
      lineheight = 0.95
    ),

    axis.text.x = element_text(
      size = 10
    ),

    axis.ticks.y = element_blank(),

    panel.grid.major.x = element_line(
      color = "#E8ECEF",
      linewidth = 0.3
    ),

    legend.position = "top",
    legend.justification = "left",

    plot.title.position = "plot",
    plot.caption.position = "plot",

    plot.title = element_text(
      face = "bold",
      size = 14
    ),

    plot.subtitle = element_text(
      size = 10
    ),

    plot.caption = element_text(
      size = 8,
      hjust = 0
    ),

    plot.margin = margin(14, 18, 12, 12)
  )

p_top20


# 13. 保存 Top 20 barplot
# ------------------------------------------------------------

ggsave(
  "GREAT_BP_Apes_specific_Top20.pdf",
  plot = p_top20,
  width = 12,
  height = 9.2,
  bg = "white"
)

ggsave(
  "GREAT_BP_Apes_specific_Top20.png",
  plot = p_top20,
  width = 12,
  height = 9.2,
  dpi = 300,
  bg = "white"
)


# ============================================================
# Region + Gene 双显著 GO BP barplot
# ============================================================


# 14. 整理双显著条目的绘图数据
# ------------------------------------------------------------

bp_both$description


# GO 名称自动换行

bp_both$label <- str_wrap(
  bp_both$description,
  width = 48
)


# 设置绘图顺序

bp_both$GO <- factor(
  bp_both$id,
  levels = rev(bp_both$id)
)


# 15. 绘制 Region + Gene 双显著 barplot
# ------------------------------------------------------------

p_both <- ggplot(
  bp_both,
  aes(x = score, y = GO)
) +

  geom_col(
    width = 0.72,
    fill = "#236D85"
  ) +

  geom_text(
    aes(label = sprintf("%.1f", score)),
    hjust = -0.18,
    size = 3
  ) +

  scale_y_discrete(
    labels = setNames(bp_both$label, bp_both$id)
  ) +

  scale_x_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +

  labs(
    title = "GO Biological Process enrichment of putative ape-specific peaks",

    subtitle = paste0(
      nrow(bp_both),
      " terms significant in both region- and gene-based tests"
    ),

    x = expression(-log[10]("Region BH-FDR")),

    y = NULL
  ) +

  theme_classic(base_size = 11) +

  theme(
    axis.text.y = element_text(
      size = 9,
      color = "black",
      lineheight = 0.95
    ),

    axis.text.x = element_text(
      size = 10
    ),

    axis.ticks.y = element_blank(),

    panel.grid.major.x = element_line(
      color = "#E8ECEF",
      linewidth = 0.3
    ),

    plot.title.position = "plot",

    plot.title = element_text(
      face = "bold",
      size = 14
    ),

    plot.subtitle = element_text(
      size = 10
    ),

    plot.margin = margin(14, 18, 12, 12)
  )

p_both


# 16. 保存双显著 barplot
# ------------------------------------------------------------

plot_height <- max(6.5, 0.42 * nrow(bp_both) + 1.8)

ggsave(
  "GREAT_BP_Apes_specific_Region_and_gene.pdf",
  plot = p_both,
  width = 12,
  height = plot_height,
  bg = "white"
)

ggsave(
  "GREAT_BP_Apes_specific_Region_and_gene.png",
  plot = p_both,
  width = 12,
  height = plot_height,
  dpi = 300,
  bg = "white"
)


# ============================================================
# GO Biological Process Word cloud
# ============================================================


# 17. 提取双显著 GO BP 条目中的单词
# ------------------------------------------------------------

library(wordcloud)

words <- strsplit(
  tolower(bp_both$description),
  "[^a-z0-9]+"
)

words


# 18. 去除常见介词和通用词
# ------------------------------------------------------------

stop_words <- c(
  "a", "an", "the", "of", "in", "on",
  "at", "to", "and", "or", "by", "for",
  "from", "with", "as", "via", "involved",
  "process", "processes", "pathway",
  "pathways", "biological"
)

words <- lapply(words, function(x) {

  x <- x[nchar(x) >= 3]

  x <- x[!x %in% stop_words]

  x[x == "metabolic"] <- "metabolism"

  # 同一个 GO 条目中的重复词只计算一次

  unique(x)

})


# 19. 统计单词出现的频率
# ------------------------------------------------------------

word_freq <- sort(
  table(unlist(words)),
  decreasing = TRUE
)

word_freq

word_df <- data.frame(
  word = names(word_freq),
  freq = as.numeric(word_freq)
)

word_df$word[word_df$word == "p450"] <- "P450"

head(word_df)

write.csv(
  word_df,
  "GREAT_BP_Apes_specific_word_frequency.csv",
  row.names = FALSE
)


# 20. 绘制词云图
# ------------------------------------------------------------

set.seed(447)

wordcloud(
  words = word_df$word,
  freq = word_df$freq,
  scale = c(3.2, 0.7),
  min.freq = 1,
  max.words = nrow(word_df),
  random.order = FALSE,
  rot.per = 0.15,
  colors = "#E32636",
  fixed.asp = TRUE
)


# 21. 保存词云图
# ------------------------------------------------------------

pdf(
  "GREAT_BP_Apes_specific_wordcloud.pdf",
  width = 8,
  height = 6
)

set.seed(447)

wordcloud(
  words = word_df$word,
  freq = word_df$freq,
  scale = c(3.2, 0.7),
  min.freq = 1,
  max.words = nrow(word_df),
  random.order = FALSE,
  rot.per = 0.15,
  colors = "#E32636",
  fixed.asp = TRUE
)

dev.off()


# ============================================================
# Top 100 GO BP semantic clustering and Treemap
# ============================================================


# 22. 加载需要的包
# ------------------------------------------------------------

library(rrvgo)
library(org.Hs.eg.db)
library(GO.db)


# 23. 准备 Top 100 GO ID 和显著性分数
# ------------------------------------------------------------

head(bp_top100)

go_id <- bp_top100$id

go_score <- bp_top100$score

names(go_score) <- go_id

head(go_score)


# 24. 计算 GO BP 语义相似性
# ------------------------------------------------------------

sim_matrix <- calculateSimMatrix(
  x = go_id,
  orgdb = "org.Hs.eg.db",
  ont = "BP",
  method = "Rel"
)

dim(sim_matrix)

sim_matrix[1:5, 1:5]


# 查看未进入语义聚类的 GO ID

excluded_id <- setdiff(
  go_id,
  rownames(sim_matrix)
)

excluded_id

excluded_terms <- subset(
  bp_top100,
  id %in% excluded_id
)

write.csv(
  excluded_terms,
  "GREAT_BP_Apes_specific_Top100_excluded.csv",
  row.names = FALSE
)


# 25. 进行 GO BP 语义聚类
# ------------------------------------------------------------

reduced_terms <- reduceSimMatrix(
  simMatrix = sim_matrix,
  scores = go_score[rownames(sim_matrix)],
  threshold = 0.7,
  orgdb = "org.Hs.eg.db"
)

head(reduced_terms)

table(reduced_terms$parentTerm)


# 查看语义簇数量

length(unique(reduced_terms$parent))


# 26. 合并语义聚类和原始富集结果
# ------------------------------------------------------------

bp_cluster <- merge(
  reduced_terms,
  subset(bp_top100, select = -score),
  by.x = "go",
  by.y = "id",
  all.x = TRUE
)

bp_cluster <- bp_cluster[
  order(bp_cluster$region_rank),
]

head(bp_cluster)


# 27. 保存语义聚类结果
# ------------------------------------------------------------

write.csv(
  bp_cluster,
  "GREAT_BP_Apes_specific_Top100_cluster.csv",
  row.names = FALSE
)

write.csv(
  sim_matrix,
  "GREAT_BP_Apes_specific_similarity.csv"
)


# 28. 绘制 Treemap
# ------------------------------------------------------------

# 矩形面积表示 -log10(Region BH-FDR)
# 颜色表示不同的 GO 语义簇

set.seed(447)

treemapPlot(
  reducedTerms = reduced_terms,
  size = "score",
  title = "",
  fontsize.labels = c(15, 10),
  fontface.labels = c(2, 1),
  border.lwds = c(2, 0.6),
  inflate.labels = FALSE,
  force.print.labels = TRUE
)


# 29. 保存 Treemap
# ------------------------------------------------------------

pdf(
  "GREAT_BP_Apes_specific_Top100_treemap.pdf",
  width = 14,
  height = 12
)

set.seed(447)

treemapPlot(
  reducedTerms = reduced_terms,
  size = "score",
  title = "",
  fontsize.labels = c(15, 10),
  fontface.labels = c(2, 1),
  border.lwds = c(2, 0.6),
  inflate.labels = FALSE,
  force.print.labels = TRUE
)

dev.off()