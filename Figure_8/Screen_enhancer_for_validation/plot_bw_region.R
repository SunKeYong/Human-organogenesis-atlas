# plot observed and predicted accessibility across cell type models

library(Seurat)
library(Signac)
#devtools::install_github("GreenleafLab/ArchR", ref="master", repos = BiocManager::repositories())
library(ArchR)
library(GenomicRanges)
#library(EnsDb.Mmusculus.v79)
#library(BSgenome.Mmusculus.UCSC.mm10)
#library(DropletUtils)
#library(JASPAR2020)
#library(TFBSTools)

library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(gplots)
library(gridExtra)

#remotes::install_github("chris-mcginnis-ucsf/DoubletFinder")
#library(DoubletFinder)
#library(scDblFinder)

#library(TCseq)
#library(gprofiler2)
#library(UpSetR)

library(Matrix)
library(patchwork)
library(parallel)

library(rvest)
library(jsonlite)


palette <- c("#FDCDA1","#FF99C9","#9970A1","#9999F9",## 1-4
                "#F1A039","#59B9D2","#2A6364","#F0DFF9",## 5-8
                "#EB5A5F","#76EEB0","#56BC74") ## 9-11

clusters <- c("C1.18","C2.18","C3.1","C4.6","C5.1","C6.2","C7.2","C8.15","C9.6","C10.2","C11.1")

predicted <- list("/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C1.18_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C2.18_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C3.1_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C4.6_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C5.1_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C6.2_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C7.2_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C8.15_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C9.6_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C10.2_marker_region_predict_pred_bw_chrombpnet.bigwig",
  "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/Average_C11.1_marker_region_predict_pred_bw_chrombpnet.bigwig")
names(predicted) <- clusters
#observed <- list("/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C1.18.bw",
 # "/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C2.18.bw",
  #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C3.1.bw",
  #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C4.6.bw",
  #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C5.1.bw",
  #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C6.2.bw",
  #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C7.2.bw",
  #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C8.15.bw",
  #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C9.6.bw",
 #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C10.2.bw",
  #"/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C11.1.bw")
observed <- list("/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C1.18_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C2.18_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C3.1_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C4.6_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C5.1_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C6.2_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C7.2_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C8.15_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C9.6_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C10.2_unstranded.bigwig",
  "/home/oulin/Human_embryo_project_T250614/FileSave/cut_site_bigwig/C11.1_unstranded.bigwig") 
names(observed) <- clusters

regions <- c("chr2-168910280-168910781",#C1.18
"chr1-60732982-60733483",#C2.18
"chr2-217827577-217828078",#C3.1
"chr5-126914708-126915209",#C4.6
"chr18-58413627-58414626",#C5.1
"chr1-16017909-16018410",#C6.2
"chr14-61203007-61203508",#C7.2
"chr11-126082515-126083016",#C8.15
"chr2-29650780-29651281",#C9.6
"chr12-9118108-9118609",#C10.2
"chr2-224407184-224407685")#C11.1
names(regions) <- clusters

regions[10:11]
regions <-regions[10:11]
#
p_observed <- list()
for(i in names(regions)){
  p_observed[[i]] <- BigwigTrack(
    regions[i],
    observed,
    smooth=100,
    extend.upstream = 400,
    extend.downstream = 400,
    type = "coverage",
    y_label = i,
    bigwig.scale = "common")+
    scale_fill_manual(values = palette)
    
}

p_predicted <- list()
for(i in names(regions)){
  p_predicted[[i]] <- BigwigTrack(
    regions[i],
    predicted,
    smooth=100,
    extend.upstream = 400,
    extend.downstream = 400,
    type = "line",
    y_label = i,
    bigwig.scale = "common") + 
    scale_color_manual(values = rep("black", 11))
}
library(ggpubr)
ggpubr::ggarrange(plotlist = p_predicted, common.legend = T, ncol = 2)
ggpubr::ggarrange(plotlist = p_observed, common.legend = T, ncol = 2)

#独立坐标系，物理对齐，去掉y轴
# 1. 定义一个极简化的对齐样式函数
# is_pred 参数用来处理预测图层的透明背景
simplify_style <- function(p, is_pred = FALSE) {
  p <- p + 
    theme_void() + 
    theme(
      strip.text = element_blank(), 
      legend.position = "none",
      plot.margin = margin(0, 5, 0, 5, "pt") # 左右留 5pt 缝隙，防止 Region 粘在一起
    ) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  
  if (is_pred) {
    p <- p + theme(plot.background = element_blank(), panel.background = element_blank())
  }
  return(p)
}

# 2. 简洁的循环
final_columns <- lapply(names(regions), function(i) {
  
  # 统一处理两个图层
  p_obs  <- simplify_style(p_observed[[i]])
  p_pred <- simplify_style(p_predicted[[i]], is_pred = TRUE)
  
  # 物理叠加并返回
  p_obs + inset_element(p_pred, 0, 0, 1, 1, align_to = "full")
})

# 3. 一键出图
final_plot <- wrap_plots(final_columns, nrow = 1)
final_plot
ggsave(
  filename = "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_counts_scores_bw/marker_region_predict/pre_bw/average_chrombpnet_bw/10_11_predicted_tracks.pdf", 
  plot = final_plot, 
  width = 8,       # 宽度（单位通常为英寸，因为是横向排版，建议设大一点）
  height = 20,       # 高度
  device = "pdf"
)


#---调用和修改BigwigTrack源代码，提取出每个碱基的信号，计算平均值，然后绘制气泡图----------------------------------------------------------------------------------------------------------------------
# convert region argument to genomic coordinates
# region can be a string, name of a gene, or GRanges object
library(RcppRoll)
FindRegion <- function(
  object,
  region,
  sep = c("-", "-"),
  assay = NULL,
  extend.upstream = 0,
  extend.downstream = 0
) {
  if (!is(object = region, class2 = "GRanges")) {
    # first try to convert to coordinates, if not lookup gene
    region <- tryCatch(
      expr = suppressWarnings(
        expr = StringToGRanges(regions = region, sep = sep)
      ),
      error = function(x) {
        region <- LookupGeneCoords(
          object = object,
          assay = assay,
          gene = region
        )
        return(region)
      }
    )
    if (is.null(x = region)) {
      stop("Gene not found")
    }
  }
  region <- suppressWarnings(expr = Extend(
    x = region,
    upstream = extend.upstream,
    downstream = extend.downstream
  )
  )
  return(region)
}

BigwigTrack_getdata <- function(
  region,
  bigwig,
  smooth = 200,
  extend.upstream = 0,
  extend.downstream = 0,
  type = "coverage",
  y_label = "bigWig",
  bigwig.scale = "common",
  ymax = NULL,
  max.downsample = 3000,
  downsample.rate = 0.1
) {
  if (!inherits(x = bigwig, what = "list")) {
    bigwig <- list("bigWig" = bigwig)
  }
  possible_types <- c("line", "heatmap", "coverage")
  if (!(type %in% possible_types)) {
    stop(
      "Invalid type requested. Choose ",
      paste(possible_types, collapse = ", ")
    )
  }
  if (.Platform$OS.type == "windows") {
    message("BigwigTrack not supported on Windows")
    return(NULL)
  }
  if (!requireNamespace("rtracklayer", quietly = TRUE)) {
    message("Please install rtracklayer. http://www.bioconductor.org/packages/rtracklayer/")
    return(NULL)
  }
  region <- FindRegion(
    object = NULL,
    region = region,
    sep = c("-", "-"),
    extend.upstream = extend.upstream,
    extend.downstream = extend.downstream
  )
  if (!inherits(x = region, what = "GRanges")) {
    stop("region should be a GRanges object")
  }
  all.data <- data.frame()
  for (i in seq_along(bigwig)) {
    region_data <- rtracklayer::import(
      con = bigwig[[i]],
      which = region,
      as = "NumericList"
    )[[1]]
    if (!is.null(x = smooth)) {
      region_data <- roll_mean(x = region_data, n = smooth, fill = 0L)
    }
    region_data <- data.frame(
      position = start(x = region):end(x = region),
      score = region_data,
      stringsAsFactors = FALSE,
      bw = names(x = bigwig)[[i]]
    )
    if (bigwig.scale == "separate") {
      # scale to fraction of max for each separately
      file.max <- max(region_data$score, na.rm = TRUE)
      region_data$score <- region_data$score / file.max
    }
    all.data <- rbind(all.data, region_data)
  }
  all.data$bw <- factor(x = all.data$bw, levels = names(x = bigwig))
  window.size = width(x = region)
  sampling <- ceiling(x = max(max.downsample, window.size * downsample.rate))
  coverages <- slice_sample(.data = all.data, n = sampling)
  
  covmax <- signif(x = max(coverages$score, na.rm = TRUE), digits = 2)
  if (is.null(x = ymax)) {
    ymax <- covmax
  } else if (is.character(x = ymax)) {
    if (!startsWith(x = ymax, prefix = "q")) {
      stop("Unknown ymax requested. Must be NULL, a numeric value, or 
           a quantile denoted by 'qXX' with XX the desired quantile value,
           e.g. q95 for 95th percentile")
    }
    percentile.use <- as.numeric(
      x = sub(pattern = "q", replacement = "", x = as.character(x = ymax))
    ) / 100
    ymax <- covmax * percentile.use
  }
  ymin <- 0
  
  # perform clipping
  coverages$score[coverages$score > ymax] <- ymax 
  
  if (type == "line") {
    p <- ggplot(
      data = coverages,
      mapping = aes_string(x = "position", y = "score", color = "bw")
    ) + geom_line() +
      facet_wrap(facets = ~bw, strip.position = "left", ncol = 1) +
      scale_color_grey()
  } else if (type == "heatmap") {
    # different downsampling needed for heatmap
    # cut into n bins and average within each bin
    all.data$bin <- floor(x = all.data$position / smooth)
    all.data <- group_by(all.data, bin, bw)
    all.data <- mutate(all.data, score = mean(x = score))
    all.data <- ungroup(all.data)
    all.data <- unique(x = all.data[, c("bin", "score", "bw")])
    p <- ggplot(
      data = all.data,
      mapping = aes_string(x = "bin", y = 1, fill = "score")
    ) + geom_tile() + scale_fill_viridis_c() +
      facet_wrap(facets = ~bw, strip.position = "left", ncol = 1)
  } else if (type == "coverage") {
    p <- ggplot(
      data = coverages,
      mapping = aes_string(x = "position", y = "score", fill = "bw")
    ) + geom_area() +
      facet_wrap(facets = ~bw, strip.position = "left", ncol = 1) +
      scale_fill_grey()
  }
  chromosome <- as.character(x = seqnames(x = region))
  p <- p + theme_browser(axis.text.y = TRUE) +
    xlab(label = paste0(chromosome, " position (bp)")) +
    ylab(label = y_label)
  # 将plot和作图用的数据一起返回
  return(list(
    #plot = p,
    all.data = all.data,
    coverages = coverages
  ))
}

#all celltype在C6.2_C8.15_C11.1marker_peak的预测结果
clusters <-c("C1.1","C1.2","C1.3","C1.4","C1.5","C1.6","C1.7","C1.8","C1.9","C1.10","C1.11","C1.12","C1.13","C1.14","C1.15","C1.16","C1.17","C1.18","C1.19","C1.20","C1.21","C1.22","C1.23","C1.24",
"C2.1","C2.2","C2.3","C2.4","C2.5","C2.6","C2.7","C2.8","C2.9","C2.10","C2.11","C2.12","C2.13","C2.14","C2.15","C2.16","C2.17","C2.18","C2.19","C2.20","C2.21","C2.22","C2.23","C2.24","C2.25","C2.26",
"C3.1","C3.2","C3.3","C3.4","C3.5",
"C4.1","C4.2","C4.3","C4.4","C4.5","C4.6","C4.7",#去掉C5.1和C6.2，后面单独添加
"C6.1","C6.3","C6.4","C6.5","C6.6","C6.7","C6.8","C6.9","C6.10","C6.11","C6.12","C6.13","C6.14","C6.15","C6.16","C6.17",
"C7.1","C7.2","C7.3",
"C8.1","C8.2","C8.3","C8.4","C8.5","C8.6","C8.7","C8.8","C8.9","C8.10","C8.11","C8.12","C8.13","C8.14","C8.15","C8.16",
"C9.1","C9.2","C9.3","C9.4","C9.5","C9.6","C9.7","C9.8","C9.9",
"C10.1","C10.2","C10.3","C10.4","C10.5","C10.6","C10.7","C10.8","C10.9","C10.10","C10.11","C10.12","C10.13","C10.14",
"C11.1","C11.2","C11.3","C11.4","C11.5","C11.6","C11.7","C11.8","C11.9")
# 1. 定义大类与子类的对应关系列表
mapping_list <- list(
  "Hs_C1CNS_neurons" = c("C1.1","C1.2","C1.3","C1.4","C1.5","C1.6","C1.7","C1.8","C1.9","C1.10","C1.11","C1.12","C1.13","C1.14","C1.15","C1.16","C1.17","C1.18","C1.19","C1.20","C1.21","C1.22","C1.23","C1.24"),
  "Hs_C2Epi"           = c("C2.1","C2.2","C2.3","C2.4","C2.5","C2.6","C2.7","C2.8","C2.9","C2.10","C2.11","C2.12","C2.13","C2.14","C2.15","C2.16","C2.17","C2.18","C2.19","C2.20","C2.21","C2.22","C2.23","C2.24","C2.25","C2.26"),
  "Hs_C3Erythroid" = c("C3.1","C3.2","C3.3","C3.4","C3.5"),
  "Hs_C4Eye"            = c("C4.1","C4.2","C4.3","C4.4","C4.5","C4.6","C4.7"),
  "Hs_C6Mesoderm"    = c("C6.1","C6.3","C6.4","C6.5","C6.6","C6.7","C6.8","C6.9","C6.10","C6.11","C6.12","C6.13","C6.14","C6.15","C6.16","C6.17"),#去掉C5.1和C6.2，后面单独添加
  "Hs_C7Muscle_cells" = c("C7.1","C7.2","C7.3"),
  "Hs_C8NOE" = c("C8.1","C8.2","C8.3","C8.4","C8.5","C8.6","C8.7","C8.8","C8.9","C8.10","C8.11","C8.12","C8.13","C8.14","C8.15","C8.16"),
  "Hs_C9PNS" = c("C9.1","C9.2","C9.3","C9.4","C9.5","C9.6","C9.7","C9.8","C9.9"),
  "Hs_C10white_blood_cells" = c("C10.1","C10.2","C10.3","C10.4","C10.5","C10.6","C10.7","C10.8","C10.9","C10.10","C10.11","C10.12","C10.13","C10.14"),
  "Hs_C11Endothelium" = c("C11.1","C11.2","C11.3","C11.4","C11.5","C11.6","C11.7","C11.8","C11.9"))
# 2. 将列表转换为长表格 (Data Frame)
mapping_df <- do.call(rbind, lapply(names(mapping_list), function(x) {
  data.frame(group = x, id = mapping_list[[x]])
}))
head(mapping_df)
dim(mapping_df)
# 3. 定义路径模板
template_predicted <- "/home/oulin/chrombpnet/chrombpnet_use_snakefile/%s/output/predict/%s/pre_bw/fold_0/C6.2_C8.15_C11.1_marker_peak_pred_bw_chrombpnet_nobias.bw"
# 4. 一次性生成所有路径
predicted <- sprintf(template_predicted, mapping_df$group, mapping_df$id)
predicted <- as.list(predicted)
names(predicted) <- clusters
print(head(predicted, 10))
#单独添加C5.1和C6.2的路径
predicted$C6.2 <- "/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_predicting/pre_bw/fold_0/C6.2_C8.15_C11.1_marker_peak_pred_bw_chrombpnet_nobias.bw"
predicted$C5.1 <- "/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_predicting/pre_bw/fold_0/C6.2_C8.15_C11.1_marker_peak_pred_bw_chrombpnet_nobias.bw"
tail(predicted)
#
template_observed <- "/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/%s.bw"
observed <- sprintf(template_observed, mapping_df$id)
observed <- as.list(observed)
names(observed) <- clusters
print(head(observed, 10))
#单独添加C5.1和C6.2的路径
observed$C5.1 <- "/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C5.1.bw"
observed$C6.2 <- "/home/oulin/Human_embryo_project_T250614/FileSave/Bigwig_files/C6.2.bw"
tail(observed)

regions <- c(
  "chr2-46564387-46565387",
  "chr3-38532983-38533983",
  "chr7-35465516-35466516",
  "chr15-34795205-34796205",
  "chr10-86683953-86684953",
  "chr17-35147223-35148223",
  "chr19-50500410-50501410",
  "chr22-42697257-42698257",
  "chr3-46863037-46864037",
  "chr1-109307078-109308078",
  "chr1-201377259-201378259",
  "chr14-24130888-24131888",
  "chr14-23437844-23438844",
  "chr14-105470948-105471948",
  "chr1-91601348-91602348",
  "chr17-47208708-47209708",
  "chr1-16017705-16018705",
  "chr14-23435330-23436330",
  "chr1-10663196-10664196",
  "chr20-44136810-44137810",
  "chr1-16012566-16013566",
  "chr14-29389746-29390746",
  "chr11-126082276-126083276",
  "chr10-36766603-36767603",
  "chr13-71759579-71760579",
  "chr13-100811107-100812107",
  "chr4-112403361-112404361",
  "chr3-62365257-62366257",
  "chr1-156430542-156431542",
  "chr8-76775135-76776135",
  "chr18-59386942-59387942",
  "chr3-45508994-45509994",
  "chr13-106529583-106530583",
  "chr1-156412657-156413657",
  "chr5-87872665-87873665",
  "chr6-122779020-122780020",
  "chr3-193943490-193944490",
  "chr4-127015423-127016423",
  "chr5-87787530-87788530",
  "chr1-167328383-167329383",
  "chr2-16406175-16407175",
  "chr7-42152479-42153479",
  "chr18-45362951-45363951",
  "chr2-240296121-240297121",
  "chr7-20793024-20794024",
  "chr15-89469923-89470923",
  "chr11-31763992-31764992",
  "chr3-58581111-58582111",
  "chr11-30774408-30775408",
  "chr1-101203537-101204537",
  "chr11-44004868-44005868",
  "chr8-76686883-76687883",
  "chr1-156431667-156432667",
  "chr10-35949421-35950421",
  "chr7-17993828-17994828",
  "chr5-160555979-160556979",
  "chr12-82883605-82884605",
  "chr5-88396959-88397959",
  "chr5-10338772-10339772",
  "chr14-28766220-28767220",
  "chr1-160061905-160062905",
  "chr1-160210319-160211319",
  "chr13-72141790-72142790",
  "chr5-88539606-88540606",
  "chr19-54420476-54421476",
  "chr14-28763942-28764942",
  "chr3-113086266-113087266",
  "chr1-94592188-94593188",
  "chr9-973727-974727",
  "chr11-31813500-31814500",
  "chr2-150327464-150328464",
  "chr15-89399229-89400229",
  "chr9-115278057-115279057",
  "chr14-29391534-29392534",
  "chr5-93891475-93892475",
  "chr5-87944285-87945285",
  "chr5-87770359-87771359",
  "chr7-121797344-121798344",
  "chr5-88684521-88685521",
  "chr16-17160899-17161899",
  "chr2-60215090-60216090",
  "chr9-27497659-27498659",
  "chr10-117550922-117551922",
  "chr9-15146079-15147079",
  "chr5-36717007-36718007",
  "chr2-72897892-72898892",
  "chr15-45326397-45327397",
  "chr2-85287558-85288558",
  "chr13-25910594-25911594",
  "chr10-16986167-16987167",
  "chr7-34058742-34059742",
  "chr1-156439399-156440399",
  "chrX-24999269-25000269",
  "chr2-195687330-195688330",
  "chr2-43100443-43101443",
  "chr1-68216837-68217837",
  "chr12-24014759-24015759",
  "chr8-59028941-59029941",
  "chr15-69531006-69532006",
  "chr14-30272955-30273955",
  "chr6-118100875-118101875",
  "chr7-98686720-98687720",
  "chr4-112523344-112524344",
  "chr3-25903828-25904828",
  "chr5-52961336-52962336",
  "chr13-39770386-39771386",
  "chr4-151992478-151993478",
  "chr9-86644369-86645369",
  "chr5-72182920-72183920",
  "chr11-33891038-33892038",
  "chr2-104051923-104052923",
  "chr3-94159187-94160187",
  "chr6-163943759-163944759",
  "chr4-17722049-17723049",
  "chr1-156428988-156429988",
  "chr2-63048884-63049884",
  "chr5-88045506-88046506",
  "chr3-71684112-71685112",
  "chr8-101172138-101173138",
  "chr18-70221359-70222359",
  "chr13-99971337-99972337",
  "chr4-150366167-150367167",
  "chr1-50416322-50417322",
  "chr1-206037362-206038362",
  "chr5-156434169-156435169",
  "chr13-96851502-96852502",
  "chr5-22844388-22845388",
  "chr1-50423036-50424036",
  "chr7-94587773-94588773",
  "chr14-56648110-56649110",
  "chr7-42133001-42134001",
  "chr12-76156336-76157336",
  "chr4-112411696-112412696",
  "chr1-204637277-204638277",
  "chr7-94239583-94240583",
  "chr18-28521829-28522829",
  "chr3-187274546-187275546",
  "chrX-555523-556523",
  "chr5-127428438-127429438",
  "chr2-98241683-98242683",
  "chr5-107964430-107965430",
  "chr3-9230773-9231773",
  "chr1-50699749-50700749",
  "chr15-89412512-89413512",
  "chr10-100485447-100486447",
  "chr12-41626882-41627882",
  "chr5-129397793-129398793",
  "chr1-181759321-181760321",
  "chr3-182237847-182238847",
  "chr3-193960314-193961314",
  "chr14-68088781-68089781",
  "chr5-90562832-90563832",
  "chr11-59426040-59427040",
  "chr3-62368509-62369509",
  "chr10-71514220-71515220",
  "chr2-182818625-182819625",
  "chr6-126143647-126144647",
  "chr14-23486933-23487933",
  "chr11-31799128-31800128",
  "chr12-77392367-77393367",
  "chr15-64635572-64636572",
  "chr2-136509965-136510965",
  "chr4-153227137-153228137",
  "chr4-112510096-112511096",
  "chr7-21028316-21029316",
  "chr16-56295778-56296778",
  "chr13-94706406-94707406",
  "chr11-78100328-78101328",
  "chr11-118704899-118705899",
  "chr10-117549772-117550772",
  "chr5-88665528-88666528",
  "chr16-49416087-49417087",
  "chr6-108165485-108166485",
  "chr10-35638809-35639809",
  "chr1-77016115-77017115",
  "chr2-155546449-155547449",
  "chr7-121914347-121915347",
  "chr4-98522260-98523260",
  "chr18-4907932-4908932",
  "chr3-88912099-88913099",
  "chrX-68880523-68881523",
  "chr11-78825299-78826299",
  "chr12-19065588-19066588",
  "chr7-2616821-2617821",
  "chr10-86244115-86245115",
  "chr12-103012652-103013652",
  "chr7-138186759-138187759",
  "chr7-8189332-8190332",
  "chr5-72123645-72124645",
  "chr4-34718187-34719187",
  "chr8-28588958-28589958",
  "chr21-24938926-24939926",
  "chr3-4001681-4002681",
  "chr8-93846522-93847522",
  "chr3-114684763-114685763",
  "chr10-35637083-35638083",
  "chr12-22766632-22767632",
  "chr2-84386326-84387326",
  "chr17-71827928-71828928",
  "chr5-96247799-96248799",
  "chr10-105843856-105844856",
  "chr5-88683236-88684236",
  "chr11-16402746-16403746",
  "chr14-74203244-74204244",
  "chr12-32270453-32271453",
  "chr9-106286682-106287682",
  "chr21-32918449-32919449",
  "chr2-16329817-16330817",
  "chr2-114460969-114461969",
  "chr7-91872-92872",
  "chr3-62374074-62375074",
  "chr13-62031036-62032036",
  "chr8-76403538-76404538",
  "chr15-67501492-67502492",
  "chr2-171965787-171966787",
  "chr2-167946169-167947169",
  "chr10-84244379-84245379",
  "chr2-207970160-207971160",
  "chr20-37267579-37268579",
  "chr9-112120163-112121163",
  "chr11-87639663-87640663",
  "chr5-103389544-103390544",
  "chr5-88487816-88488816",
  "chr1-108051396-108052396",
  "chr8-79959979-79960979",
  "chr20-16005575-16006575",
  "chr2-63013099-63014099",
  "chr17-65545615-65546615",
  "chr9-976026-977026",
  "chr1-11355236-11356236",
  "chr5-88204074-88205074",
  "chr5-93299493-93300493",
  "chr9-14316256-14317256",
  "chr2-208039431-208040431",
  "chr4-112516121-112517121",
  "chr10-58137549-58138549",
  "chr3-180743932-180744932",
  "chr6-162856688-162857688",
  "chr1-178052672-178053672",
  "chr15-55676181-55677181",
  "chr18-45291551-45292551",
  "chr2-181326610-181327610",
  "chr6-93272585-93273585",
  "chr5-9196311-9197311",
  "chr21-16070805-16071805",
  "chr1-107867054-107868054",
  "chr3-10553390-10554390",
  "chr8-38440313-38441313",
  "chr4-151541251-151542251",
  "chrX-140504622-140505622",
  "chr1-182615940-182616940",
  "chr7-147990745-147991745",
  "chr2-103176032-103177032",
  "chr17-32323826-32324826",
  "chr12-12086549-12087549",
  "chr12-16603262-16604262",
  "chr10-71528146-71529146",
  "chr3-158164844-158165844",
  "chr4-112452692-112453692",
  "chr4-108370957-108371957",
  "chr1-55032704-55033704",
  "chr2-55138311-55139311",
  "chr7-31709893-31710893",
  "chr4-112343326-112344326",
  "chr3-125119916-125120916",
  "chr11-31810874-31811874",
  "chr2-108934958-108935958",
  "chr14-23511840-23512840",
  "chr18-27921947-27922947",
  "chr6-167441911-167442911",
  "chr15-89389370-89390370",
  "chr9-124000818-124001818",
  "chr12-12520710-12521710",
  "chr6-149225601-149226601",
  "chr6-7978376-7979376",
  "chr5-71956311-71957311",
  "chr10-86046983-86047983",
  "chr8-20279954-20280954",
  "chr2-147449115-147450115",
  "chr7-42068590-42069590",
  "chr6-98787154-98788154",
  "chr2-10162524-10163524",
  "chr7-20403950-20404950",
  "chr2-240154672-240155672",
  "chr9-971581-972581",
  "chr5-88690602-88691602",
  "chr12-16787946-16788946",
  "chr10-74418214-74419214",
  "chr9-3401263-3402263",
  "chr2-201859690-201860690",
  "chr8-41360579-41361579",
  "chr9-27353349-27354349",
  "chr3-27992739-27993739",
  "chr20-61370621-61371621",
  "chr5-10601071-10602071",
  "chr3-181717586-181718586",
  "chr10-117804050-117805050",
  "chr11-79082584-79083584",
  "chr2-232519516-232520516",
  "chr6-108120033-108121033",
  "chr5-145520809-145521809",
  "chr1-14887503-14888503",
  "chr3-62420858-62421858",
  "chr13-77853307-77854307",
  "chr21-36817777-36818777",
  "chr20-11248565-11249565",
  "chr12-4044840-4045840",
  "chr4-168784735-168785735",
  "chr11-96084733-96085733",
  "chr3-64638708-64639708",
  "chr9-22356807-22357807",
  "chr5-117262243-117263243",
  "chr5-113213275-113214275",
  "chr18-75655021-75656021",
  "chr2-120892945-120893945",
  "chr1-159941294-159942294",
  "chr7-55526520-55527520",
  "chr11-36212702-36213702",
  "chr4-128635244-128636244",
  "chr12-97173727-97174727",
  "chr10-117542138-117543138",
  "chr12-3931501-3932501",
  "chr9-123776621-123777621",
  "chr1-74504821-74505821",
  "chr1-97500417-97501417",
  "chr6-43926334-43927334",
  "chr1-155195848-155196848",
  "chr9-14530968-14531968",
  "chr12-42446552-42447552",
  "chr3-124882651-124883651",
  "chr18-69557085-69558085",
  "chr5-88672890-88673890",
  "chr7-117068364-117069364",
  "chr4-95044171-95045171",
  "chr8-64266505-64267505",
  "chr3-15982299-15983299",
  "chr5-88685935-88686935",
  "chr19-12912657-12913657",
  "chr10-121525869-121526869",
  "chr15-85905482-85906482",
  "chr5-153572433-153573433",
  "chr5-88544223-88545223",
  "chr11-121695993-121696993",
  "chr9-34624347-34625347",
  "chr5-38725040-38726040",
  "chr7-50690322-50691322",
  "chr6-107045918-107046918",
  "chr4-17687647-17688647",
  "chr4-66123689-66124689",
  "chr15-63323805-63324805",
  "chr14-38405253-38406253",
  "chr10-110822451-110823451",
  "chr2-229417656-229418656",
  "chr17-57406200-57407200",
  "chr10-99536632-99537632",
  "chr19-42352214-42353214",
  "chr5-88551399-88552399",
  "chr9-136542180-136543180",
  "chr6-170007102-170008102",
  "chr16-63981405-63982405",
  "chr11-126083794-126084794",
  "chr5-16735842-16736842",
  "chr13-112103541-112104541",
  "chr18-62751131-62752131",
  "chr2-63057682-63058682",
  "chr7-115476301-115477301",
  "chr8-60059914-60060914",
  "chr11-110173705-110174705",
  "chr4-76458903-76459903",
  "chr7-70572816-70573816",
  "chr13-94947754-94948754",
  "chr9-114037978-114038978",
  "chr12-106582369-106583369",
  "chr10-121709954-121710954",
  "chr15-92780476-92781476",
  "chr2-204265390-204266390",
  "chr11-2806820-2807820",
  "chr13-66344557-66345557",
  "chr4-156137747-156138747",
  "chr3-193772003-193773003",
  "chr14-68137456-68138456",
  "chr6-19691399-19692399",
  "chr11-82756911-82757911",
  "chr6-125611483-125612483",
  "chr14-28774087-28775087",
  "chr4-159047919-159048919",
  "chr5-72178878-72179878",
  "chrX-1924921-1925921",
  "chr11-43516170-43517170",
  "chr15-89395176-89396176",
  "chr5-103498889-103499889",
  "chr7-157683584-157684584",
  "chr11-92308768-92309768",
  "chrX-120358501-120359501",
  "chr15-93061413-93062413",
  "chr3-9098794-9099794",
  "chr2-110770395-110771395",
  "chr18-28086448-28087448",
  "chr14-93926786-93927786",
  "chr16-85593169-85594169",
  "chr9-69542706-69543706",
  "chr13-112072179-112073179",
  "chr10-78913449-78914449",
  "chr11-36454588-36455588",
  "chr5-151917653-151918653",
  "chr10-17230930-17231930",
  "chr1-156421311-156422311",
  "chr12-120397409-120398409",
  "chr2-133674344-133675344",
  "chr9-81826225-81827225",
  "chr6-163396460-163397460",
  "chr7-131600233-131601233",
  "chr9-136599528-136600528",
  "chr13-110126310-110127310",
  "chr5-11588449-11589449",
  "chr10-71254017-71255017",
  "chr9-136674380-136675380",
  "chr12-96445672-96446672",
  "chr22-39282623-39283623",
  "chr10-31697274-31698274",
  "chr15-40918415-40919415",
  "chr8-54457421-54458421",
  "chr11-124759386-124760386",
  "chr5-149288078-149289078",
  "chr9-113589071-113590071",
  "chr2-224406917-224407917",
  "chr3-169117058-169118058",
  "chr1-94048153-94049153",
  "chr18-7370468-7371468",
  "chr14-38256018-38257018",
  "chr8-33554359-33555359",
  "chr3-8638702-8639702",
  "chr3-52429386-52430386",
  "chr9-136673232-136674232",
  "chr1-21909601-21910601",
  "chr15-57337570-57338570",
  "chr3-50322830-50323830",
  "chr9-14238132-14239132",
  "chr8-10715822-10716822",
  "chr2-233084213-233085213",
  "chr1-204461291-204462291",
  "chr19-34269749-34270749",
  "chr3-15635846-15636846",
  "chr8-54152896-54153896",
  "chr6-150682982-150683982",
  "chr16-84184496-84185496",
  "chr17-64390314-64391314",
  "chr17-7021884-7022884",
  "chr9-27117435-27118435",
  "chr16-66359610-66360610",
  "chr13-106919323-106920323",
  "chr9-131713937-131714937",
  "chr8-141226735-141227735",
  "chr5-141680467-141681467",
  "chr14-92459268-92460268",
  "chr8-141021506-141022506",
  "chr10-119270794-119271794",
  "chr12-47816690-47817690",
  "chr8-10730108-10731108",
  "chr9-136662428-136663428",
  "chr2-54673229-54674229",
  "chr1-43300427-43301427",
  "chr5-139462276-139463276",
  "chr4-16858155-16859155",
  "chr9-104829450-104830450",
  "chr6-3323814-3324814",
  "chr12-54427648-54428648",
  "chr20-17750099-17751099",
  "chr7-131581186-131582186",
  "chr11-58004404-58005404",
  "chr3-129015415-129016415",
  "chr17-82845032-82846032",
  "chr4-129545581-129546581",
  "chr20-23085887-23086887",
  "chr1-41013569-41014569",
  "chr16-2169789-2170789",
  "chr1-171654930-171655930",
  "chr6-36827466-36828466",
  "chr13-40313224-40314224",
  "chr2-37656685-37657685",
  "chr11-11535301-11536301",
  "chr1-155166140-155167140",
  "chr13-98910172-98911172",
  "chr10-71263040-71264040",
  "chr1-234918207-234919207",
  "chr9-136511646-136512646",
  "chr19-7188709-7189709",
  "chr1-21899726-21900726",
  "chr1-115084498-115085498",
  "chr22-50672230-50673230",
  "chr17-75509479-75510479",
  "chr17-20086402-20087402",
  "chr8-54381709-54382709",
  "chr17-42407137-42408137",
  "chr1-153697818-153698818",
  "chr18-48680618-48681618",
  "chr9-131116537-131117537",
  "chr8-103151857-103152857",
  "chr15-66661183-66662183",
  "chr3-50242884-50243884",
  "chr3-158659479-158660479",
  "chr1-34842612-34843612",
  "chr5-141805528-141806528",
  "chr2-158715722-158716722",
  "chr10-35379091-35380091",
  "chr22-39234684-39235684",
  "chr2-133486516-133487516",
  "chr2-224401528-224402528",
  "chr20-4730415-4731415",
  "chr3-159711306-159712306",
  "chr14-105192832-105193832",
  "chr1-231028356-231029356",
  "chr9-110114591-110115591",
  "chr9-136714060-136715060",
  "chr21-32524071-32525071",
  "chr1-18926273-18927273",
  "chr13-28408269-28409269",
  "chr18-55387404-55388404",
  "chr5-111551200-111552200",
  "chr3-195885929-195886929",
  "chr6-148367062-148368062",
  "chr7-51121819-51122819",
  "chr15-40928746-40929746",
  "chr15-40906060-40907060",
  "chr8-10584562-10585562",
  "chr20-48762937-48763937",
  "chr21-45319208-45320208",
  "chr1-3415148-3416148",
  "chr13-111176732-111177732",
  "chr16-66381942-66382942",
  "chr1-161013397-161014397",
  "chr14-91405188-91406188",
  "chr2-120239428-120240428",
  "chr7-151088936-151089936",
  "chr16-3086990-3087990",
  "chr3-119278981-119279981",
  "chr6-11649994-11650994",
  "chr3-129618736-129619736",
  "chr11-128334367-128335367",
  "chr11-19676129-19677129",
  "chr9-121325779-121326779",
  "chr14-105196125-105197125",
  "chr3-128555241-128556241",
  "chr5-178118055-178119055",
  "chr6-30682215-30683215",
  "chr22-17063188-17064188",
  "chr5-141816397-141817397",
  "chr13-41613799-41614799",
  "chr19-4648017-4649017",
  "chr11-65611143-65612143",
  "chr3-194254931-194255931",
  "chr3-14803990-14804990",
  "chr22-21942234-21943234",
  "chr1-112700334-112701334",
  "chr7-150993180-150994180",
  "chr9-131270243-131271243",
  "chr3-183555211-183556211",
  "chr11-76578239-76579239",
  "chr1-34843917-34844917",
  "chr11-45025833-45026833",
  "chr12-108837983-108838983",
  "chr8-13129412-13130412",
  "chr9-137320412-137321412",
  "chr17-42319563-42320563",
  "chr3-194930412-194931412",
  "chr20-35166025-35167025",
  "chr6-12584677-12585677",
  "chr18-63137854-63138854",
  "chr19-46727956-46728956",
  "chr5-142296654-142297654",
  "chr12-62785558-62786558",
  "chr7-45888975-45889975",
  "chr2-110101057-110102057",
  "chr20-32516722-32517722",
  "chr4-74116763-74117763",
  "chr5-141835578-141836578",
  "chr5-54985341-54986341",
  "chr6-164097511-164098511",
  "chr19-3670602-3671602",
  "chr2-233418547-233419547",
  "chr12-12784987-12785987",
  "chr22-19524097-19525097",
  "chr20-64053654-64054654",
  "chr10-92690324-92691324",
  "chr1-66335746-66336746",
  "chr14-90408918-90409918",
  "chr5-88826952-88827952",
  "chr2-20578672-20579672",
  "chr1-37999247-38000247",
  "chr1-159922898-159923898",
  "chr1-27111827-27112827",
  "chr20-63686539-63687539",
  "chr10-44995983-44996983",
  "chr11-34186200-34187200",
  "chr13-28494663-28495663",
  "chr16-66364129-66365129",
  "chr20-32469618-32470618",
  "chr10-71244343-71245343",
  "chr9-34363603-34364603",
  "chr16-49775770-49776770",
  "chr1-201538459-201539459",
  "chr1-153608518-153609518",
  "chr5-141681492-141682492",
  "chr7-141674028-141675028",
  "chr2-209495721-209496721",
  "chr13-106680480-106681480",
  "chr8-10563535-10564535",
  "chr14-76772512-76773512",
  "chr10-102599470-102600470",
  "chr8-37798261-37799261",
  "chr9-136646118-136647118",
  "chr20-64038695-64039695",
  "chr3-129606419-129607419",
  "chr20-48750855-48751855",
  "chr19-38665607-38666607",
  "chr5-172748032-172749032")
names(regions) <- seq_along(regions)
length(regions)

#1获得每个细胞在每个区域的信号数据
#修改extend.upstream和extend.downstream由400改为0，就只计算1000bp peak区域内的信号值
p_predicted_getdata <- list()
for(i in names(regions)){
  p_predicted_getdata[[i]] <- BigwigTrack_getdata(
    regions[i],
    predicted,
    extend.upstream = 0,
    extend.downstream = 0,
    type = "line",
    y_label = i,
    bigwig.scale = "common")
}
length(p_predicted_getdata)
head(p_predicted_getdata[[1]]$all.data)

#2计算每个区域的平均信号值
# 初始化空数据框
avg_signal_df <- data.frame()

# 遍历每个区域的结果
for (region_name in names(p_predicted_getdata)) {
  region_data <- p_predicted_getdata[[region_name]]$all.data  # 取出该区域的所有碱基数据
  
  # 按细胞类型（bw）分组，计算平均信号
  library(dplyr)
  region_avg <- region_data %>%
    group_by(bw) %>%
    summarise(avg_signal = mean(score, na.rm = TRUE), .groups = "drop") %>%
    mutate(region = region_name)  # 添加区域列
  
  # 合并到总数据框
  avg_signal_df <- rbind(avg_signal_df, region_avg)
}
# 查看结果结构
head(avg_signal_df)
#write.csv(avg_signal_df,"/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/data/region_for_predict/C6.2_marker_peak/C6.2_C8.15_C11.1_marker_peak_avg_signal_predicted.csv",row.names = F)
#write.csv(avg_signal_df,"/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/data/region_for_predict/C6.2_marker_peak/C6.2_C8.15_C11.1_marker_peak_avg_signal_observed.csv",row.names = F)
avg_signal_df <- read.csv("/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/data/region_for_predict/C6.2_marker_peak/C6.2_C8.15_C11.1_marker_peak_avg_signal_predicted.csv")
#avg_signal_df <- read.csv("/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/data/region_for_predict/C6.2_marker_peak/C6.2_C8.15_C11.1_marker_peak_avg_signal_observed.csv")
#
#3绘制气泡图
library(ggplot2)
p <- ggplot(avg_signal_df, aes(x = region, y = bw, size = avg_signal)) +
  geom_point(alpha = 0.7, color = "steelblue") +  # 可改用 color 映射其他变量
  scale_size_continuous(range = c(1, 10)) +       # 调整气泡大小范围
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),  # 旋转X轴标签
    axis.title = element_text(size = 12)
  ) +
  labs(
    title = "Average signal per cell type across regions",
    x = "Region",
    y = "Cell type",
    size = "Avg signal"
  )

print(p)

#4
# 假设 avg_signal_df 已包含所有区域各细胞类型的平均信号
# 列名：bw, avg_signal, region
library(dplyr)

sorted_all <- avg_signal_df[which(avg_signal_df$region<=21),] %>%
  filter(bw == "C6.2") %>%
  arrange(desc(avg_signal))
selected_regions_C6.2_Top10 <- head(sorted_all$region, 10)
selected_regions_C6.2_Top10 #21 5 17 14 11 20 7 19 13 6
selected_regions_C6.2_Top15 <- head(sorted_all$region, 15)
selected_regions_C6.2_Top15 #21 5 17 14 11 20 7 19 13 6 4 1 2 16 10
selected_regions_C6.2_Top20 <- head(sorted_all$region, 20)
selected_regions_C6.2_Top20 # 21 5 17 14 11 20 7 19 13 6 4 1 2 16 10 3 18 15 8 12

#sorted_all <- avg_signal_df[which(avg_signal_df$region %in% selected_regions_C8.15), ] %>%
sorted_all <- avg_signal_df[which(avg_signal_df$region>21 & avg_signal_df$region<=415),] %>%
  filter(bw == "C8.15") %>%
  arrange(desc(avg_signal))
selected_regions_C8.15_Top10 <- head(sorted_all$region, 10)
selected_regions_C8.15_Top10 #59  95  71 217  51  31 375  41 259 345
selected_regions_C8.15_Top15 <- head(sorted_all$region, 15)
selected_regions_C8.15_Top15 #59  95  71 217  51  31 375  41 259 345 244 267  81 110  76
selected_regions_C8.15_Top20 <- head(sorted_all$region, 20)
selected_regions_C8.15_Top20 # 59  95  71 217  51  31 375  41 259 345 244 267  81 110  76 335 392  25 253 186

#sorted_all <- avg_signal_df[which(avg_signal_df$region %in% selected_regions_C11.1), ] %>%
sorted_all <- avg_signal_df[which(avg_signal_df$region>415 & avg_signal_df$region<=616),] %>%
  filter(bw == "C11.1") %>%
  arrange(desc(avg_signal))
selected_regions_C11.1_Top10 <- head(sorted_all$region, 10)
selected_regions_C11.1_Top10 #448 561 472 491 588 539 479 589 452 420
selected_regions_C11.1_Top15 <- head(sorted_all$region, 15)
selected_regions_C11.1_Top15 #448 561 472 491 588 539 479 589 452 420 425 440 495 487 572
selected_regions_C11.1_Top20 <- head(sorted_all$region, 20)
selected_regions_C11.1_Top20 #448 561 472 491 588 539 479 589 452 420 425 440 495 487 572 524 584 610 549 522
#4-2绘制气泡图
library(ggplot2)
#p2 <- ggplot(avg_signal_df[avg_signal_df$region %in% selected_regions, ], aes(x = region, y = bw, size = avg_signal)) +
p2 <- ggplot(avg_signal_df[avg_signal_df$region %in% c(selected_regions_C8.15_Top15), ], aes(x = factor(region), y = bw, size = avg_signal)) +
  geom_point(alpha = 0.7, color = "steelblue") +  # 可改用 color 映射其他变量
  scale_size_continuous(range = c(1, 10)) +       # 调整气泡大小范围
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),  # 旋转X轴标签
    axis.title = element_text(size = 12)
  ) +
  labs(
    title = "Average signal per cell type across regions",
    x = "Region",
    y = "Cell type",
    size = "Avg signal"
  )

print(p2)
