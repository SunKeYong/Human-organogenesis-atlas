# ------------------------------------------------------------
# 1. 清空变量，加载软件包
# ------------------------------------------------------------

rm(list = ls(all.names = TRUE))
Sys.umask("022")

library(data.table)


# ------------------------------------------------------------
# 2. 设置工作路径
# ------------------------------------------------------------

project <- "/home/sunkeyong/Human_em/Process_data_for_publish"

input <- file.path(project, "Files")

output <- file.path(project, "Ckeck_list16")

dir.create(output, recursive = TRUE, showWarnings = FALSE)

setwd(output)

dir.create("work", showWarnings = FALSE)


# bigWigAverageOverBed 软件路径

tool <- "/home/sunkeyong/.local/bin/bigWigAverageOverBed"


# ------------------------------------------------------------
# 3. 读取全部 peak 坐标
# ------------------------------------------------------------

peak <- fread(
  file.path(input, "HE_Peak_anno_meta.csv"),
  select = c("chr", "start", "end")
)


# 添加 peak ID

peak$peak_id <- paste0(
  peak$chr, ":",
  peak$start, "-",
  peak$end
)


# ------------------------------------------------------------
# 4. 准备 BED 文件
# 坐标已经是 BED 格式，不需要对 start 加减 1
# ------------------------------------------------------------

bed <- peak[, .(
  chr,
  start,
  end,
  peak_id
)]

fwrite(
  bed,
  file = "./work/HE_Peak.bed",
  sep = "\t",
  col.names = FALSE,
  row.names = FALSE,
  quote = FALSE
)


# ------------------------------------------------------------
# 5. 设置五个保守性指标
# ------------------------------------------------------------

conservation_list <- c(
  "phastCons100way",
  "phastCons470way",
  "phyloP100way",
  "phyloP447way",
  "phyloP470way"
)


# ------------------------------------------------------------
# 6. 分别计算五个保守性指标
# ------------------------------------------------------------

for (i in conservation_list) {

  print(i)


  # 输入 bigWig 文件

  bw_file <- file.path(
    input,
    paste0("hg38.", i, ".bw")
  )


  # 输入 BED 文件

  bed_file <- "./work/HE_Peak.bed"


  # 输出保守性计算结果

  out_file <- paste0(
    "./work/HE_Peak_conservation.",
    i,
    ".tab"
  )


  # 使用 bigWigAverageOverBed 计算保守性

  system2(
    command = tool,
    args = c(
      bw_file,
      bed_file,
      out_file
    )
  )


  # 读取计算结果

  score <- fread(
    out_file,
    header = FALSE,
    sep = "\t"
  )


  # 设置列名

  colnames(score) <- c(
    "peak_id",
    "size",
    "covered",
    "sum",
    "mean0",
    "mean"
  )


  # 完全没有信号覆盖的 peak 设置为 NA

  score[covered == 0, mean := NA_real_]


  # 按照 peak ID 匹配原始 peak 顺序

  idx <- match(
    peak$peak_id,
    score$peak_id
  )


  # 提取第六列 mean
  # 仅计算有信号覆盖碱基的平均保守性分数

  peak[[i]] <- score$mean[idx]

}


# ------------------------------------------------------------
# 7. 整理最终结果
# ------------------------------------------------------------

HE_Peak_conservation <- peak[, .(
  peak_id,
  chr,
  start,
  end,
  phastCons100way,
  phastCons470way,
  phyloP100way,
  phyloP447way,
  phyloP470way
)]


# ------------------------------------------------------------
# 8. 保存最终结果
# ------------------------------------------------------------

fwrite(
  HE_Peak_conservation,
  file = "HE_Peak_conservation_recomputed.csv",
  na = "",
  row.names = FALSE,
  quote = FALSE
)