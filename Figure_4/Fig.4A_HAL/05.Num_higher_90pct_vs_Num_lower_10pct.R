library(ggplot2)
library(RColorBrewer)

df <- read.table(
    "/home/oulin/hal_447/alignment_fraction/peak_species_alignment_fraction_matrix.tsv",
    header = TRUE,
    sep = "\t",
    row.names = 1,
)
head(df[,c(1,2,3,4,5)])
dim(df)

#447-alignment
species_cols <- grep("Anc", colnames(df), invert = TRUE, value = TRUE)
df2=df[, species_cols]
dim(df2)

n_aligned_higher_perct90 <- rowSums(df2 >= 0.9, na.rm = TRUE)
n_aligned_lower_perct10 <- rowSums(df2 <= 0.1, na.rm = TRUE)
max(n_aligned_higher_perct90)
max(n_aligned_lower_perct10)

df2$n_aligned_higher_perct90 <- n_aligned_higher_perct90
df2$n_aligned_lower_perct10 <- n_aligned_lower_perct10

# df：包含两列物种计数的数据框
plot_df <- data.frame(
    peak_id = rownames(df2),
    x = df2$n_aligned_lower_perct10,
    y = df2$n_aligned_higher_perct90
)
head(plot_df)
# densCols：内部使用核密度估计（Kernel Density Estimation, KDE）。
#对于散点图中的每一个点 (x, y)，它会计算该点周围有多“拥挤”。然后根据这个密度值，映射到你提供的颜色渐变上（密度低是浅色/冷色，密度高是深色/暖色）。最终返回一个与 x 长度相同的十六进制颜色代码（例如 "#FF0000"）向量
#brewer.pal(11, "Spectral")：从 RColorBrewer 包中提取 11 种 "Spectral" 调色板的颜色（通常是红-橙-黄-绿-蓝渐变）；rev(...)：反转颜色顺序。反转后变成蓝-绿-黄-橙-红。这意味着密度低的区域是蓝色，密度高的区域是红色。
#colorRampPalette(...)：把上面的 11 种颜色封装成一个渐变函数，densCols 会根据需要生成任意数量的颜色
plot_df$color <- densCols(
    plot_df$x,
    plot_df$y,
    bandwidth = c(5, 5), #核密度估计的带宽。如果不提供，函数会自动通过 bw.nrd0 计算。手动调大可以让密度图更平滑，调小则更锐利。
    nbin = 256, #用于计算密度的网格数量。默认是 128。增加这个值会让密度计算更精细，但也会稍微变慢。
    colramp = colorRampPalette(
        rev(brewer.pal(11, "Spectral"))
    )
)

#
n_species <- 446

p <- ggplot(plot_df, aes(x = x, y = y, color = color)) +
    geom_point(size = 0.3) +
    scale_color_identity() +
    coord_fixed(
        xlim = c(0, n_species),
        ylim = c(0, n_species),
        expand = FALSE
    ) +
    labs(
        x = expression("Number of species with alignment " <= 10 * "%"),
        y = expression("Number of species with alignment " >= 90 * "%")
    ) +
    theme_classic()
p
ggsave(
    "/home/oulin/hal_447/alignment_fraction/zoonomia_447_density_plot.pdf",
    plot = p,
    width = 6,
    height = 6,
    device = cairo_pdf
)
#--对高密度区域分析---------------------------------
library(dplyr)
#根据目前的图，可以先定义以下区域；边界可依据实际峰的位置再微调：
classified_df <- plot_df %>%
    mutate(
        hotspot = case_when(

            # 左上角：几乎所有物种中都高度保守
            x <= 25 & y >= 345 ~
                "Highly_conserved",

            x <= 100 & between(y, 220, 250) ~
                "Primate_evolving",
            x <= 100 & between(y, 170, 200) ~
                "Anthropoid_evolving",
            x <= 100 & between(y, 90, 110) ~
                "Catarrhine_evolving",
            x <= 25 & y <= 20 ~
                "Apes_evolving",

            x >= 195 &
                between(y, 220, 250) ~
                "Primate_specific",
            x >= 245 &
                between(y, 170, 200) ~
                "Anthropoid_specific",
            x >= 330 &
                between(y, 90, 110) ~
                "Catarrhine_specific",
            x >= 425 & y <= 20 ~
                "Apes_specific",

            between(x, 195, 226) & between(y, 170, 200) ~
                "Anthropoid_evolving_nonprimate_depleted",
            between(x, 195, 226) & between(y, 90, 110) ~
                "Catarrhine_evolving_nonprimate_depleted",
            between(x, 245, 276) & between(y, 90, 110) ~
                "Catarrhine_evolving_nonanthropoid_depleted",
            between(x, 245, 276) & y <= 20 ~
                "Apes_evolving_nonanthropoid_depleted",
            between(x, 330, 356) & y <= 20 ~
                "Apes_evolving_noncatarrhine_depleted",

            TRUE ~ "Other"
        )
    )
head(classified_df)
#统计每组数量：
classified_df %>%
    count(hotspot, name = "n_CRE", sort = TRUE) %>%
    mutate(
        proportion = n_CRE / sum(n_CRE),
    )
write.csv(
    classified_df,
    file = "/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/human_peak_classified_df.csv",
    row.names = FALSE,   # 不加会多出一列行名
    quote = FALSE        # 字符串不加引号，文件更干净；需要时删掉这行
)
#####
classified_df <- read.csv("/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/human_peak_classified_df.csv",sep=",")
head(classified_df)
align_group_df <- read.csv("/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/peak_group_align90.tsv",sep="\t")
head(align_group_df)
merged_df <- merge(classified_df, align_group_df,
  by.x = "peak_id",
  by.y = "X",
  all = TRUE          # 保留全部；如只要交集可改 all = FALSE
)
head(merged_df)
rownames(merged_df) <- merged_df$peak_id
#
p <- ggplot(merged_df, aes(x = x, y = y, color = human_specific_align90)) +
  geom_point(size = 0.3) +
  scale_color_manual(
    values = c("TRUE" = "#E64B35", "FALSE" = "grey75"),
    labels = c("TRUE" = "Human-specific (≥90%)", "FALSE" = "Other"),
    name   = NULL
  ) +
  coord_fixed(
    xlim = c(0, n_species),
    ylim = c(0, n_species),
    expand = FALSE
  ) +
  labs(
    x = expression("Number of species with alignment " <= 10 * "%"),
    y = expression("Number of species with alignment " >= 90 * "%")
  ) +
  theme_classic()
p
#
ggsave(
  filename = "/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/human_peak_plot.png",
  plot = p,
  width = 6, height = 6, dpi = 300
)
#####
#提取某一组：
Apes_specific_cCREs <- classified_df %>%
    filter(hotspot == "Apes_specific")
Apes_specific_cCREs_bed <- do.call(rbind, strsplit(Apes_specific_cCREs$peak_id, "[:-]"))
Apes_specific_cCREs_bed <- as.data.frame(Apes_specific_cCREs_bed, stringsAsFactors = FALSE)
colnames(Apes_specific_cCREs_bed) <- c("chrom", "start", "end")
Apes_specific_cCREs_bed$start <- as.integer(Apes_specific_cCREs_bed$start)
Apes_specific_cCREs_bed$end   <- as.integer(Apes_specific_cCREs_bed$end)
head(Apes_specific_cCREs_bed)
write.table(Apes_specific_cCREs_bed, "/home/oulin/hal_447/alignment_fraction/Apes_specific_cCREs.bed",
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
#画出每个区域：
#ggplot(classified_df, aes(x = x, y = y, color = hotspot)) +
 #   geom_point(size = 0.25, alpha = 0.7) +
  #  coord_fixed(
   #     xlim = c(0, 446),
    #    ylim = c(0, 446),
     #   expand = FALSE
    #) +
    #theme_classic()
##1.画水平/垂直线
# 从 case_when 中提取的区域边界
#x_cuts <- c(30, 90, 245, 330, 425)
#y_cuts <- c(20, 95, 115, 170, 200, 215, 245, 345)
#p <- ggplot(plot_df, aes(x = x, y = y, color = color)) +
 #   geom_point(size = 0.3) +
  #  scale_color_identity() +
   # geom_vline(
    #    xintercept = x_cuts,
     #   linetype = "dashed",
      #  color    = "grey40",
       # linewidth = 0.25,
        #inherit.aes = FALSE          # 避免继承 color=color 映射
    #) +
    #geom_hline(
     #   yintercept = y_cuts,
      #  linetype = "dashed",
       # color    = "grey40",
        #linewidth = 0.25,
        #inherit.aes = FALSE
    #) +
    #coord_fixed(
     #   xlim = c(0, n_species),
     #   ylim = c(0, n_species),
      #  expand = FALSE
    #) +
    #labs(
     #   x = expression("Number of species with alignment " <= 10 * "%"),
      #  y = expression("Number of species with alignment " >= 90 * "%")
    #) +
    #theme_classic()
#p

##2.只把区域画框
#rects <- data.frame(
 #   hotspot = c(
  #      "Highly_conserved",
   #     "Primate_evolving",
    #    "New_world_monkeys_evolving",
     #   "Old_world_monkeys_evolving",
      #  "Apes_evolving",
       # "New_world_monkeys_specific",
        #"Old_world_monkeys_specific",
        #"Apes_specific"
    #),
    #xmin = c(  0,   0,   0,   0,   0, 245, 330, 425),
    #xmax = c( 25,  100,  100,  100,  25, n_species-170, n_species-90, n_species),
    #ymin = c(345, 220, 170,  90,   0, 170,  90,   0),
    #ymax = c(n_species, 250, 200, 110, 20, 200, 110, 20)
#)

#p <- ggplot(plot_df, aes(x = x, y = y, color = color)) +
 #   geom_point(size = 0.3) +
  #  scale_color_identity() +
   # geom_rect(
    #    data = rects,
     #   aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      #  inherit.aes = FALSE,
       # color = "red",
        #fill  = NA,
        #linetype = "dashed",
        #linewidth = 0.8
    #) +
    #coord_fixed(
     #   xlim = c(0, n_species),
      #  ylim = c(0, n_species),
       # expand = FALSE
    #) +
    #labs(
     #   x = expression("Number of species with alignment " <= 10 * "%"),
      #  y = expression("Number of species with alignment " >= 90 * "%")
    #) +
    #theme_classic()
###使用 tribble() 会比多个向量更容易检查
library(tibble)
rects <- tribble(
    ~hotspot,                                         ~xmin, ~xmax,      ~ymin, ~ymax,

    "Highly_conserved",                                   0,    25,        345, n_species,

    "Primate_evolving",                                   0,   100,        220, 250,
    "Anthropoid_evolving",                                0,   100,        170, 200,
    "Catarrhine_evolving",                                0,   100,         90, 110,
    "Apes_evolving",                                      0,    25,          0, 20,

    "Primate_specific",                                 195,   226,        220, 250,
    "Anthropoid_specific",                              245,   276,        170, 200,
    "Catarrhine_specific",                              330,   356,         90, 110,
    "Apes_specific",                                    425, n_species,      0, 20,

    "Anthropoid_evolving_nonprimate_depleted",           195,   226,        170, 200,

    "Catarrhine_evolving_nonprimate_depleted",           195,   226,         90, 110,
    "Catarrhine_evolving_nonanthropoid_depleted",        245,   276,         90, 110,

    "Apes_evolving_nonanthropoid_depleted",              245,   276,          0, 20,
    "Apes_evolving_noncatarrhine_depleted",              330,   356,          0, 20
)

library(ggplot2)
library(ggrastr)
p <- ggplot(
    plot_df,
    aes(x = x, y = y, color = color)
) +
    # 仅将百万个散点栅格化
    ggrastr::rasterise(
        geom_point(size = 0.3),
        dpi = 600
    ) +
    scale_color_identity() +

    geom_rect(
        data = rects,
        aes(xmin = xmin,xmax = xmax,ymin = ymin,ymax = ymax),
        inherit.aes = FALSE,
        color = "red",
        fill = NA,
        linetype = "dashed",
        linewidth = 0.8
    ) +

    coord_fixed(
        xlim = c(0, n_species),
        ylim = c(0, n_species),
        expand = FALSE
    ) +

    labs(
        x = expression("Number of species with alignment " <= 10 * "%"),
        y = expression("Number of species with alignment " >= 90 * "%")
    ) +

    theme_classic()
p
ggsave(
    "/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/zoonomia_447_density_plot_with_regions.pdf",
    device = cairo_pdf,
    plot = p,
    width = 6,
    height = 6,
    units = "in",
    dpi = 600
)
#统计每个热点中，各物种达到90%比对的CRE数量
hotspots_to_analyze <- setdiff(
    unique(classified_df$hotspot),
    "Other"
)
hotspots_to_analyze

species_alignment_summary <- lapply(hotspots_to_analyze, function(hs) {
    #取出属于该热点的所有 peak_id
    peak_ids <- classified_df$peak_id[
        classified_df$hotspot == hs
    ]

    sub_mat <- as.matrix(
        df2[peak_ids, species_cols, drop = FALSE]
    )
    #每一行表示“某一个 hotspot × 某一个物种”的统计结果
    data.frame(
        hotspot = hs,
        species = colnames(sub_mat),
        n_CRE_total = nrow(sub_mat),#该热点中总 CRE 数，即 sub_mat 的行数
        n_CRE_align90 = colSums( #该物种在这些 CRE 中，比对比例 ≥0.9 的 CRE 数量
            sub_mat >= 0.9,
            na.rm = TRUE
        ),
        n_CRE_below10 = colSums( #该物种在这些 CRE 中，比对比例 <=0.1 的 CRE 数量
            sub_mat <= 0.1,
            na.rm = TRUE
        ),
        stringsAsFactors = FALSE
    )
}) %>%
    bind_rows() %>%
    mutate(
        fraction_CRE_align90 = n_CRE_align90 / n_CRE_total,
        fraction_CRE_below10 = n_CRE_below10 / n_CRE_total
    )
head(species_alignment_summary)
dim(species_alignment_summary)

#筛选 Highly_conserved 热点，按 fraction_CRE_align90 降序排列，看看哪些物种在该热点中 90% 比对比例最高
species_alignment_summary %>%
    filter(hotspot == "Highly_conserved") %>%
    arrange(desc(fraction_CRE_align90))
#读取哺乳动物物种注释表
mammals_447_anno <- read.csv("/home/oulin/hal_447/alignment_fraction/plot/447_mammals_anno.csv",sep=",",header=TRUE)
dim(mammals_447_anno)
head(mammals_447_anno)
rownames(mammals_447_anno) <- mammals_447_anno$species
head(mammals_447_anno)
#
mammals_446_anno=mammals_447_anno[species_cols, ]
dim(mammals_446_anno)
head(mammals_446_anno)
colnames(mammals_446_anno)
unique(mammals_446_anno$order)
unique(mammals_446_anno$primates_shorthand)
mammals_446_anno$primates_shorthand[mammals_446_anno$primates_shorthand == ""] <- "Non_primate"
table(mammals_446_anno$primates_shorthand)
#用 species 列把统计结果和物种注释表连接起来
species_alignment_annotated <-
    species_alignment_summary %>%
    left_join(mammals_446_anno, by = "species")
head(species_alignment_annotated)
#按 clade 汇总
clade_alignment_summary <-
    species_alignment_annotated %>%
    group_by(hotspot, primates_shorthand) %>% #改成对应的分类层次
    summarise(
        n_species = n(),
        mean_alignment90_fraction = mean(
            fraction_CRE_align90,
            na.rm = TRUE
        ),
        median_alignment90_fraction = median(
            fraction_CRE_align90,
            na.rm = TRUE
        ),
        mean_below10_fraction = mean(
            fraction_CRE_below10,
            na.rm = TRUE
        ),
        median_below10_fraction = median(
            fraction_CRE_below10,
            na.rm = TRUE
        ),
        .groups = "drop"
    )
head(clade_alignment_summary)
clade_alignment_summary %>%
    arrange(hotspot, desc(mean_alignment90_fraction))#把汇总结果按热点排序，同一热点内按平均比对比例从高到低排列
write.csv(
    clade_alignment_summary,
    file = "/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/peak_classification_clade_alignment_summary.csv",
    row.names = FALSE,   # 不加会多出一列行名
    quote = FALSE        # 字符串不加引号，文件更干净；需要时删掉这行
)
#设置行和列的顺序
row_order <- c(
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
primate_order <- c(
    "Non_primate",
    "Lemuriforms",
    "Tarsiers",
    "New_World_monkeys",
    "Old_World_monkeys",
    "Small_apes",
    "Great_apes"
)
clade_alignment_summary <- clade_alignment_summary %>%
    mutate(
        primates_shorthand = factor(
            primates_shorthand,
            levels = primate_order
        ),
        hotspot = factor(
            hotspot,
            levels = rev(row_order) #由于ggplot的y轴第一个factor level默认显示在最下方，因此需要反转
        )
    )
#Fraction of CREs aligned >=90%
p <- ggplot(
    clade_alignment_summary,
    aes(
        x = primates_shorthand, #改成对应的分类层次
        y = hotspot,
        fill = mean_alignment90_fraction
    )
) +
    geom_tile(color = "white") +
    scale_fill_viridis_c(
        limits = c(0, 1),
        name = "Fraction of CREs\naligned >=90%"
    ) +
    labs(x = NULL, y = NULL) +
    theme_classic() +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        )
    )
ggsave(
  "/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/CREclassification_clade_align90_heatmap.pdf",
  device = cairo_pdf,
  p,
  width = 10,
  height = 10,
  units = "in",
  limitsize = FALSE
)
#Fraction of CREs aligned <=10%
p <- ggplot(
    clade_alignment_summary,
    aes(
        x = primates_shorthand, #改成对应的分类层次
        y = hotspot,
        fill = mean_below10_fraction
    )
) +
    geom_tile(color = "white") +
    scale_fill_viridis_c(
        limits = c(0, 1),
        name = "Fraction of CREs\naligned <=10%"
    ) +
    labs(x = NULL, y = NULL) +
    theme_classic() +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        )
    )
p
ggsave(
  "/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/CREclassification_clade_below10_heatmap.pdf",
  device = cairo_pdf,
  p,
  width = 10,
  height = 10,
  units = "in",
  limitsize = FALSE
)













#####################################################################################
#------------------------------------------------------------------------------------
#####################################################################################
#####################################################################################
#------------------------------------------------------------------------------------
#####################################################################################

library(dplyr)
#--------------------------------------------------
# 1. 读取 alignment fraction matrix
#--------------------------------------------------
df <- read.table(
  "/home/oulin/hal_447/alignment_fraction/peak_species_alignment_fraction_addhuman_matrix.tsv",
  header = TRUE,
  sep = "\t",
  row.names = 1,
)
head(df[,c(1,2,3,4,5)])
dim(df)
#
species_cols <- grep("Anc", colnames(df), invert = TRUE, value = TRUE)
df2=df[, species_cols]
dim(df2)

#--------------------------------------------------
# 2. 读取物种注释
#--------------------------------------------------
mammals_447_anno <- read.csv("/home/oulin/hal_447/alignment_fraction/plot/447_mammals_anno.csv",sep=",",header=TRUE)
dim(mammals_447_anno)
head(mammals_447_anno)
rownames(mammals_447_anno) <- mammals_447_anno$species
head(mammals_447_anno)
mammals_447_anno$primates_shorthand[mammals_447_anno$primates_shorthand == ""] <- "Non_primate"

# 选择分类层级
group_col <- "primates_shorthand"

#--------------------------------------------------
# 3. 匹配物种与类群！！！
#--------------------------------------------------
common_species <- intersect(colnames(df2),mammals_447_anno$species)
# 检查未匹配的物种
setdiff(colnames(df2), mammals_447_anno$species)
#
align_mat <- as.matrix(df2[, common_species, drop = FALSE]) #drop = FALSE 的作用是：当从矩阵或数据框中提取数据时，即使只剩下一行或一列，也保持原来的二维结构，不自动转换成向量
storage.mode(align_mat) <- "numeric" #确保矩阵中的元素都是数值型
#
species_anno <- mammals_447_anno[match(common_species, mammals_447_anno$species),,drop = FALSE] #match(x, table, nomatch = NA_integer_)x：需要查找的元素，table：被查找的向量，nomatch：找不到匹配值时返回什么，默认是 NA
species_groups <- as.character(species_anno[[group_col]])

# 查看各类群的物种数
table(species_groups)
#--------------------------------------------------
# 4. 按类群计算 align90 物种数量
#--------------------------------------------------
align90_mat <- align_mat >= 0.9

# 每个类群独立计算
groups <- sort(unique(species_groups))

group_align90 <- vapply(
  groups,
  function(g) {
    idx <- which(species_groups == g)
    
    rowSums(
      align90_mat[, idx, drop = FALSE]
    )
  },
  FUN.VALUE = numeric(nrow(align90_mat))
)

rownames(group_align90) <- rownames(df2)

colnames(group_align90) <- paste0(
  groups, "_align90"
)
head(group_align90)
#--------------------------------------------------
# 5. 计算 human_specific
#--------------------------------------------------
# 根据实际列名修改
human_col <- "Homo_sapiens"

# 去除 Human
nonhuman_species <- setdiff(colnames(df2),human_col)
length(nonhuman_species)

# 非人物种中 align90 的数量
nonhuman_align90_count <- rowSums(
  as.matrix(df2[, nonhuman_species, drop = FALSE]) >= 0.9,
  na.rm = TRUE)
# 如果没有任何非人物种 align >= 90%，则为 human_specific
human_specific <- nonhuman_align90_count == 0 #bool
table(human_specific) #1:3696

# 非人物种中 align10 的数量（更严格，因为都小于10%肯定小于90%）
nonhuman_align10_count <- rowSums(
  as.matrix(df2[, nonhuman_species, drop = FALSE]) <= 0.1,
  na.rm = TRUE)
# 如果在所有非人物种 align <= 10%，则为 human_specific
human_specific_10 <- nonhuman_align10_count == 446
table(human_specific_10) #1:625
#--------------------------------------------------
# 6. 合并结果
#--------------------------------------------------
result <- data.frame(
  group_align90,
  human_specific_align90 = human_specific,
  human_specific_align10 = human_specific_10,
  check.names = FALSE
)

rownames(result) <- rownames(df2)

dim(result)
head(result)

# human_specific peak 数量
table(result$human_specific_align90)


#--------------------------------------------------
# 7. 保存
#--------------------------------------------------

write.table(
  result,
  file = "/home/oulin/hal_447/alignment_fraction/Num_higher_90pct_vs_Num_lower_10pct/peak_group_align90.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = NA
)
