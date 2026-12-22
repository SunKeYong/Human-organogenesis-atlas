# 从原始可及性矩阵计算每条 peak 的 Gini index

Sys.umask("022")
options(scipen = 999)
library(data.table)
setDTthreads(4)

# 1. 读取原始矩阵
project <- "/home/sunkeyong/Human_em/Process_data_for_publish"
input <- file.path(project, "Files", "HE_peak_by_celltype_raw_matrix.tsv")
output <- file.path(project, "checklist_collection", "Ckeck_list18", "HE_peak_Gini_index.csv")

he <- fread(input, sep = "\t", header = TRUE)

# 2. 保留前四列信息，提取 131 个细胞类型的原始计数
result <- he[, .(chr, start, end, Human_Peak_rank)]
cell_types <- names(he)[-(1:4)]
count_mat <- as.matrix(he[, ..cell_types])

stopifnot(ncol(count_mat) == 131L, !anyNA(count_mat), min(count_mat) >= 0)

# 3. 按列做 CPM 归一化，每个细胞类型使用自己的总计数
libsize <- colSums(count_mat)
stopifnot(all(libsize > 0))

cpm_mat <- t(t(count_mat) / libsize * 1e6)

# 4. 计算一条 peak 在所有细胞类型中的普通 Gini 系数
gini_one <- function(x) {
  total <- sum(x)
  if (total == 0) return(NA_real_)

  x <- sort(x)
  n <- length(x)
  i <- seq_len(n)

  sum((2 * i - n - 1) * x) / (n * total)
}

# 5. 逐行计算，保留原始 BED 坐标和行序
result$Gini_score <- apply(cpm_mat, 1, gini_one)

summary(result$Gini_score)
fwrite(result, output, na = "NA")
