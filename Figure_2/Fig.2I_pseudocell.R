# make pseudocell fragment bed files in each cell types
# take C1 as one example
# 
setwd("/pseudobulk/C1/")
#
library(dplyr)
bed_list <- read.csv("txt",header = F)
bed_list <- bed_list$V1
bed_list_len <- length(bed_list)
# 
for (i in 1:bed_list_len) {
  print(i)
  input_file <- paste("./",bed_list[i],sep = "")
  bed_tmp <- read.table(input_file, header = FALSE, stringsAsFactors = FALSE)
  #
  # 从文件名提取前缀（去掉路径和扩展名）
  file_prefix <- tools::file_path_sans_ext(basename(input_file))
  # 获取所有唯一的barcodes
  unique_barcodes <- unique(bed_tmp$V4)
  
  # 随机打乱barcodes（不放回抽样）
  set.seed(123)
  shuffled_barcodes <- sample(unique_barcodes)
  
  # 计算可以组成多少个pseudo cell（每组10个barcode）
  n_pseudo_cells <- length(shuffled_barcodes) %/% 10
  
  # 创建barcode到pseudo cell的映射
  barcode_to_pseudo <- data.frame(
    barcode = shuffled_barcodes[1:(n_pseudo_cells * 10)],
    pseudo_cell = rep(paste0(file_prefix, "_pseudo_cell", 1:n_pseudo_cells), each = 10)
  )
  
  # 将映射合并回原始数据
  result <- bed_tmp %>%
    inner_join(barcode_to_pseudo, by = c("V4" = "barcode")) %>%
    mutate(V4 = pseudo_cell) %>%
    dplyr::select(-pseudo_cell)  # 明确指定dplyr的select
 # 保存数据
  write.table(result, 
              file = paste(file_prefix,".pseudo.bed",sep = ""),
              sep = "\t",           # bed文件是制表符分隔
              col.names = FALSE,    # 不保存列名
              row.names = FALSE,    # 不保存行名
              quote = FALSE,        # 不添加引号
              na = ".")             # 缺失值用.表示
}
