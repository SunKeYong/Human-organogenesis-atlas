#--peak-species-alignment-fraction-matrix-----------------------------------------------------------------------------------------
library(data.table)

indir <- "/home/oulin/hal_447/alignment_fraction/alignment_fraction_output"

#####################################
#--fraction-----------------
#####################################
#列出 indir 文件夹里的文件，匹配 .alignment_fraction.tsv 结尾的文件，并读取它们构建一个矩阵
files <- list.files(
  indir,
  pattern = "\\.alignment_fraction\\.tsv$",
  full.names = TRUE
)
files

dt_long <- rbindlist(lapply(files, function(f) {
  sp <- basename(f)
  sp <- sub("^T[0-9]+_", "", sp)
  sp <- sub("\\.alignment_fraction\\.tsv$", "", sp)

  df <- fread(
    f,
    header = FALSE,
    select = c(1, 4),#第一、四列
    col.names = c("peak_id", "fraction")
  )

  df[, species := sp]
  df
}), use.names = TRUE)
head(dt_long)

mat <- dcast(
  dt_long,
  peak_id ~ species,
  value.var = "fraction",
  fill = 0
)
mat

fwrite(mat, "/home/oulin/hal_447/alignment_fraction/peak_species_alignment_fraction_matrix.tsv", sep = "\t")


#####################################
#--count of positions-----------------
#####################################
#列出 indir 文件夹里的文件，匹配 .alignment_fraction.tsv 结尾的文件，并读取它们构建一个矩阵
files <- list.files(
  indir,
  pattern = "\\.alignment_fraction\\.tsv$",
  full.names = TRUE
)
files

dt_long <- rbindlist(lapply(files, function(f) {
  sp <- basename(f) #basename() 会去掉文件夹路径，只保留最后的文件名
  sp <- sub("^T[0-9]+_", "", sp) #删除开头的 T数字_
  sp <- sub("\\.alignment_fraction\\.tsv$", "", sp)#删除文件结尾后缀。这三步后最终获得sepcies名称

  df <- fread(
    f,
    header = FALSE,
    select = c(1, 2),#第一、二列
    col.names = c("peak_id", "aligned_bp")
  )

  df[, species := sp]#在 df 中新增一列 species，并把变量 sp 的值填入这一列的所有行
  df
}), use.names = TRUE)
head(dt_long)
dt_long[aligned_bp > 501, .N]#.N是 data.table 的特殊符号，表示筛选后行数

mat <- dcast(#把“长格式”数据转换成“宽格式”矩阵：peak x species
  dt_long,
  peak_id ~ species,
  value.var = "aligned_bp",
  fill = 0
)
mat
dim(mat)

fwrite(mat, "/home/oulin/hal_447/alignment_fraction/peak_species_alignment_count_bp_matrix.tsv", sep = "\t")

addhuman_mat <- mat
addhuman_mat$Homo_sapiens <- 501
dim(addhuman_mat)
fwrite(addhuman_mat, "/home/oulin/hal_447/alignment_fraction/peak_species_alignment_count_bp_addhuman_matrix.tsv", sep = "\t")

#####################################
#--进化树-----------------
#####################################
library(data.table)
mat <- fread("/home/oulin/hal_447/alignment_fraction/peak_species_alignment_fraction_matrix.tsv")
head(mat[,c(1,2,3,4,5)])
dim(mat)
peak_id <- mat$peak_id
x <- as.matrix(mat[, -"peak_id"])
rownames(x) <- peak_id
#x[is.na(x)] <- 0
head(x[,1:5])
species <- colnames(x)
length(species)

mat$Homo_sapiens <- 1 #把人类这一列设为 1，表示人类峰在自己身上是完全对齐的
dim(mat)
fwrite(mat, "/home/oulin/hal_447/alignment_fraction/peak_species_alignment_fraction_addhuman_matrix.tsv", sep = "\t")

binarized_mat <- x >= 0.9
head(binarized_mat)

tip_percent <- data.frame(
  node_name = species,
  percent_aligned = colMeans(binarized_mat) * 100 #因为0/1，所以colMeans直接给出 aligned 百分比
)
head(tip_percent)

fwrite(tip_percent, "/home/oulin/hal_447/alignment_fraction/plot/tip_percent.tsv", sep = "\t")

p_left_bar <- ggplot(
  tip_percent,
  aes(x = node_name, y = percent_aligned)
) +
  geom_col(width = 0.7) +
  theme_classic(base_size = 14) +
  labs(
    x = NULL,
    y = "Human peaks aligned (%)",
    title = "Percent of human peaks aligned to each species"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(p_left_bar)

ggsave(
  file.path(outdir, "binarized_percent_aligned_species.png"),
  p_left_bar,
  width = 5,
  height = 4,
  dpi = 300
)
#
#
#
library(ape)
library(tidyverse)

tree_file <- "/home/oulin/hal_447/hal_file/447-mammalian-2022v1.nh"

tree <- read.tree(tree_file)
tree
str(tree) #Phylogenetic tree with 447 tips and 445 internal nodes.

tree$edge #表示树的连接关系。两列矩阵，parent_node  child_node，每一行表示一条边。
tree$edge.length
tree$edge[10, ]
tree$edge.length[10]

#叶节点编号: Ntip(tree)
tree$tip.label #所有叶节点 / 物种名称
tree$tip.label[1] #节点 1 代表的物种
n_tip <- length(tree$tip.label)
n_tip
#内部节点编号: Nnode(tree)
tree$node.label
tree$node.label[1]

# tip 节点表
tip_df <- data.frame(
  node_name = 1:length(tree$tip.label),
  label = tree$tip.label
)
head(tip_df)
dim(tip_df)

# internal node 表
internal_df <- data.frame(
  node_name = (n_tip + 1):(n_tip + length(tree$node.label)),
  label = tree$node.label
)

head(internal_df)
dim(internal_df)

node_df <- rbind(tip_df, internal_df)
dim(node_df)
head(node_df)
tail(node_df)

# edge 表
edge_df <- data.frame(
  parent = tree$edge[, 1],
  child = tree$edge[, 2],
  branch_length = tree$edge.length
)
edge_df$node_name <- NA
#如果 child 是物种节点，就从 tree$tip.label 里取对应物种名，填入 node_name
edge_df$node_name[edge_df$child <= n_tip] <- 
  tree$tip.label[edge_df$child[edge_df$child <= n_tip]]
#给内部节点填内部节点名
edge_df$node_name[edge_df$child > n_tip] <- 
  tree$node.label[edge_df$child[edge_df$child > n_tip] - n_tip]

head(edge_df)
dim(edge_df)

#####################################################################
#标准化的时候不去掉人,只去掉root
#Homo_sapiens 是 external node，因此它的末端分支应该参与归一化和求和。唯一应该排除的是没有父分支的根节点 fullTreeAnc239，因为 root 本身没有对应的 branch length。
######################################################################
common_nodes <- intersect(colnames(binarized_mat), edge_df$node_name)
length(common_nodes)
head(common_nodes)
setdiff(colnames(binarized_mat), edge_df$node_name)#"fullTreeAnc239".可能是整个进化树的root，没有branch length
setdiff(edge_df$node_name, colnames(binarized_mat))
#
exclude_nodes <- c("fullTreeAnc239")#如果把 Homo_sapiens 的 branch length 也加进去，human-specific的CRE就会得到一个非零分数
#
common_nodes <- setdiff(common_nodes, exclude_nodes)
length(common_nodes)
#
#把每个 node_name 对应的分支长度 branch_length 转换成归一化权重(不去掉Homo_sapiens)
weight_df <- edge_df[which(edge_df$node_name %in% common_nodes),] %>%
  filter(!is.na(node_name), node_name != "") %>%
  mutate(
    normalized_branch_length = branch_length / sum(branch_length, na.rm = TRUE)
  ) %>%
  select(node_name, normalized_branch_length)
head(weight_df)
dim(weight_df)
sum(weight_df$normalized_branch_length)
#把weigh_df转成权重向量
weights <- weight_df$normalized_branch_length[
  match(common_nodes, weight_df$node_name)
]
names(weights) <- common_nodes
head(weights)
#
# 计算 evolutionary distance
library(Matrix)
X_sparse <- Matrix(
  binarized_mat[, common_nodes, drop = FALSE] * 1, #drop = FALSE 的作用是即使只剩一列，也保持结果是 matrix/data.frame，而不是自动变成一个 vector。#* 1变成0/1矩阵
  sparse = TRUE #稀疏矩阵
)
head(X_sparse)
#检查
stopifnot(
  identical(
    colnames(X_sparse),
    names(weights)
  )
)#只有identical(colnames(X_sparse), names(weights)) is TRUE才正常运行
#
evo_distance <- as.numeric(X_sparse %*% weights) #矩阵乘法，一次性计算每个 peak 的 evolutionary distance（等价于对每一行 peak 做加权求和）
#
peak_evo_df <- data.frame(
  peak_id = rownames(binarized_mat),
  evolutionary_distance = evo_distance
)
head(peak_evo_df)
write.table(
  peak_evo_df,
  "/home/oulin/hal_447/alignment_fraction/peak_evo_distance_df_final.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
min(peak_evo_df$evolutionary_distance)
max(peak_evo_df$evolutionary_distance)
head(peak_evo_df$evolutionary_distance)

# -----------------------------------------------------------------
# 进化树
# -----------------------------------------------------------------
library(ggtree)
library(ggplot2)
library(viridis)

#把 tip_percent 里的物种名，转换成 ape 树对象里的 tip 节点编号
#match(a, b) 在 b 里面寻找 a 的位置
head(node_df)
dim(node_df)
head(tip_percent)
dim(tip_percent)
tip_plot_df <- tip_percent %>%
  mutate(
    node = match(node_name, node_df$label)
  ) %>%
  filter(!is.na(node))
head(tip_plot_df)
dim(tip_plot_df)

#human_node <- match("Homo_sapiens", node_df$label)
#human_node <- match("Homo_sapiens", tree$tip.label)
#
tip_plot_df <- bind_rows(
  tip_plot_df,
  data.frame(
    node_name = "Homo_sapiens",
    node = human_node,
    percent_aligned = 100
  )
)

fwrite(tip_plot_df, "/home/oulin/hal_447/alignment_fraction/plot/tip_plot_df.tsv", sep = "\t")

tip_plot_df <-fread("/home/oulin/hal_447/alignment_fraction/plot/tip_plot_df.tsv")
head(tip_plot_df)

label_species <- c(
  "Homo_sapiens",
  "Pan_troglodytes",
  "Tupaia_chinensis",
  "Mus_musculus",
  "Oryctolagus_cuniculus",
  "Sus_scrofa"
)
#layout	one of 'rectangular', 'dendrogram', 'slanted', 'ellipse', 'roundrect', 'fan', 'circular', 'inward_circular', 'radial', 'equal_angle', 'daylight' or 'ape'
p_left_tree <- ggtree(tree,layout = "circular") %<+% tip_plot_df +
  geom_tree(
    aes(color = percent_aligned),
    linewidth = 1
  ) +
  geom_tippoint(
    aes(color = percent_aligned),
    size = 0.2
  ) +
  geom_tiplab(aes(
      label = ifelse(node_name %in% label_species, node_name, "")),size = 1.5,offset = 0.005) +
  scale_color_viridis_c(
    option = "plasma",
    na.value = "grey80"
  ) +
  theme_tree() + #theme_tree2() 会显示坐标轴
  labs(
    color = "Human peaks\naligned (%)",
    title = "Human cCRE conservation across species"
  )

print(p_left_tree)

outdir="/home/oulin/hal_447/alignment_fraction/plot"
ggsave(
  file.path(outdir, "tree_percent_aligned.pdf"),
  p_left_tree,
  width = 20,
  height = 20,
  dpi = 500
)

#----高亮灵长类分支------------
primates_node <- Ntip(tree) + which(tree$node.label == "PrimatesAnc000")
primates_node

p_left_tree <- ggtree(tree,layout = "circular") %<+% tip_plot_df +
  geom_tree(
    aes(color = percent_aligned),
    linewidth = 1
  ) +
  geom_tippoint(
    aes(color = percent_aligned),
    size = 0.2
  ) +
  geom_tiplab(aes(
      label = ifelse(node_name %in% label_species, node_name, "")),size = 1.5,offset = 0.005) +
  scale_color_viridis_c(
    option = "plasma",
    na.value = "grey80"
  ) +
  geom_point2(
  aes(subset = node == primates_node),
  size = 6,
  shape = 21,
  fill = "black",
  color = "black",
  stroke = 1
  )+
  geom_hilight(
    node = primates_node,
    fill = "grey70",
    alpha = 0.3
  )+
  theme_tree() + #theme_tree2() 会显示坐标轴
  labs(
    color = "Human peaks\naligned (%)",
    title = "Human cCRE conservation across species"
  )

print(p_left_tree)

outdir="/home/oulin/hal_447/alignment_fraction/plot"
ggsave(
  file.path(outdir, "tree_percent_aligned_highlight_primates.pdf"),
  p_left_tree,
  width = 20,
  height = 20,
  dpi = 500
)


















