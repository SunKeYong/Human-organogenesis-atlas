setwd("/home/oulin/chrombpnet/chrombpnet_use_snakefile/qc_metrics/human")
library(jsonlite)
library(dplyr)
library(ggplot2)
library(rvest)

# extracts qc metrics from chrombpnet json output file
extract_metrics_to_df <- function(json_file_path) {
  json_data <- fromJSON(json_file_path)
  
  spearmanr <- json_data$counts_metrics$peaks$spearmanr
  pearsonr <- json_data$counts_metrics$peaks$pearsonr
  mse <- json_data$counts_metrics$peaks$mse
  median_jsd <- json_data$profile_metrics$peaks$median_jsd
  median_norm_jsd <- json_data$profile_metrics$peaks$median_norm_jsd
  
  # Create a data frame
  df <- data.frame(
    spearmanr = spearmanr,
    pearsonr = pearsonr,
    mse = mse,
    median_jsd = median_jsd,
    median_norm_jsd = median_norm_jsd
  )
  
  return(df)
}

#-----Hs 所有细胞类型-------------------------------------------
major_celltypes <- c("Hs_C1CNS_neurons","Hs_C2Epi","Hs_C3Erythroid","Hs_C4Eye","Hs_C6Mesoderm","Hs_C7Muscle_cells","Hs_C8NOE","Hs_C9PNS","Hs_C10white_blood_cells","Hs_C11Endothelium")

metrics <- list()
path_to_cross_valid <- "/home/oulin/chrombpnet/chrombpnet_use_snakefile"
for(i in major_celltypes){
  for(j in c("fold_0", "fold_1", "fold_2", "fold_3", "fold_4")){
    main_path <- paste(path_to_cross_valid, i, "output/models",j,sep="/")
    # 获取所有子文件夹（具体的细胞文件夹）
    sub_cells <- list.dirs(main_path, full.names = FALSE, recursive = FALSE)
    for(cell in sub_cells) {
      cell_path <- paste(main_path, cell, sep="/")
      cross_validation <- paste0(cell, "_", j)
      json_file_path <- paste0(cell_path, "/evaluation/chrombpnet_metrics.json")
      metrics[[cross_validation]] <- extract_metrics_to_df(json_file_path)
      metrics[[cross_validation]]$celltype <- cell
      metrics[[cross_validation]]$fold <- j
    }
  }
}
#
json_C5.1_path <- "/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_training/bias_model_fibroblast05"
json_C6.2_path <- "/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_training/bias_model_fibroblast05"
#C5.1
i="C5.1"
for(j in c("fold_0", "fold_1", "fold_2", "fold_3", "fold_4")){
    cross_validation <- paste0(i, "_", j)
    json_file_path <- paste0(json_C5.1_path, "/",j, "/evaluation/chrombpnet_metrics.json")
    metrics[[cross_validation]] <- extract_metrics_to_df(json_file_path)
    metrics[[cross_validation]]$celltype <- i
    metrics[[cross_validation]]$fold <- j
}
#C6.2
i="C6.2"
for(j in c("fold_0", "fold_1", "fold_2", "fold_3", "fold_4")){
    cross_validation <- paste0(i, "_", j)
    json_file_path <- paste0(json_C6.2_path, "/",j, "/evaluation/chrombpnet_metrics.json")
    metrics[[cross_validation]] <- extract_metrics_to_df(json_file_path)
    metrics[[cross_validation]]$celltype <- i
    metrics[[cross_validation]]$fold <- j
}
metrics
length(metrics)

performance <- do.call("rbind", metrics)
performance
performance[which(performance$pearsonr < 0.6), ]#C3.5不太行
head(performance[order(performance$pearsonr), ])
head(performance[order(performance$spearmanr), ])

summary_performance <- performance %>%
  group_by(celltype) %>%
  summarise(
    mean_pearsonr = mean(pearsonr),
    std_pearsonr = sd(pearsonr),
    mean_spearmanr = mean(spearmanr),
    std_spearmanr = sd(spearmanr),
    mean_jsd=mean(median_jsd),
    std_jsd=sd(median_jsd)
  )
head(summary_performance)
write.csv(performance, file = "/home/oulin/chrombpnet/chrombpnet_use_snakefile/qc_metrics/human/Hs_all_celltype_performance.csv")
write.csv(summary_performance, file = "/home/oulin/chrombpnet/chrombpnet_use_snakefile/qc_metrics/human/Hs_all_celltype_summary_performance.csv")


library(ggplot2)
library(tidyr)
library(dplyr)
# 转成长表格式，方便 ggplot 作图
summary_performance_long <- summary_performance %>%
  select(mean_spearmanr, mean_pearsonr,mean_jsd) %>%
  pivot_longer(
    cols = everything(),
    names_to = "metric",
    values_to = "correlation"
  )
head(summary_performance_long)
p <- ggplot(summary_performance_long, aes(x = metric, y = correlation)) +
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.15,
    size = 2,
    alpha = 0.7
  ) +
  theme_classic(base_size = 14) +
  labs(
    x = NULL,
    y = "Correlation",
    title = "ChromBPNet prediction correlation"
  )
p
ggsave(
  filename = "/home/oulin/chrombpnet/chrombpnet_use_snakefile/qc_metrics/human/Hs_all_celltype_correlation_plot.pdf",
  plot = p,
  width = 8,
  height = 6
)
