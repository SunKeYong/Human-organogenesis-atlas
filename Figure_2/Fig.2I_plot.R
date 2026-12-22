#
#
setwd("./HE_fig2_Peak_UMAP_showing")
#
library(Seurat)
library(dbplyr)
#
#
raw_meta <- read.csv("Human_Peaks_adata_UMAP_metadata.csv")
head(raw_meta)
#
#
x.num <- c(rep(1,25000000),rep(0,25000000),rep(2,25000000))
head(x.num)
x.num.sample <- cbind(sample(x.num,length(raw_meta$cell)),
                      sample(x.num,length(raw_meta$cell)),
                      sample(x.num,length(raw_meta$cell)),
                      sample(x.num,length(raw_meta$cell)),
                      sample(x.num,length(raw_meta$cell)))
head(x.num.sample)
colnames(x.num.sample) <- c("F1","F2","F3","F4","F5")
rownames(x.num.sample) <- raw_meta$cell
#
HE_PeakLSI_seurat_type <- CreateSeuratObject(counts = t(x.num.sample), project = "HE_PeakLSI_seurat_type", min.cells = 0, min.features = 0)
HE_PeakLSI_seurat_type
HE_PeakLSI_seurat_type <- NormalizeData(HE_PeakLSI_seurat_type, normalization.method = "LogNormalize", scale.factor = 10000)
HE_PeakLSI_seurat_type <- FindVariableFeatures(HE_PeakLSI_seurat_type, selection.method = "vst", nfeatures = 4)
HE_PeakLSI_seurat_type <- ScaleData(HE_PeakLSI_seurat_type, features = rownames(HE_PeakLSI_seurat_type))
variablegene <- VariableFeatures(object = HE_PeakLSI_seurat_type)
HE_PeakLSI_seurat_type <- RunPCA(HE_PeakLSI_seurat_type, features = variablegene,npcs =2,reduction.name = "UMAP",reduction.key = "UMAP")
HE_PeakLSI_seurat_type
#
#
s.UMAP <- cbind(raw_meta$x,
                raw_meta$y)
#
rownames(s.UMAP ) <- raw_meta$cell
colnames(s.UMAP ) <- c("UMAP_1","UMAP_2")
head(s.UMAP)
HE_PeakLSI_seurat_type@reductions$UMAP@cell.embeddings <- s.UMAP 
#
HE_PeakLSI_seurat_type$peak_clusters_0.8 <- raw_meta$peak_clusters_0.8
HE_PeakLSI_seurat_type$peak_clusters_1 <- raw_meta$peak_clusters_1
HE_PeakLSI_seurat_type$peak_clusters_2 <- raw_meta$peak_clusters_2
HE_PeakLSI_seurat_type$peak_clusters_3 <- raw_meta$peak_clusters_3
########### #
DimPlot(HE_PeakLSI_seurat_type,group.by = "peak_clusters_0.8",reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05)+NoLegend()
DimPlot(HE_PeakLSI_seurat_type,group.by = "peak_clusters_1",reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05)+NoLegend()
DimPlot(HE_PeakLSI_seurat_type,group.by = "peak_clusters_2",reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05)+NoLegend()
DimPlot(HE_PeakLSI_seurat_type,group.by = "peak_clusters_3",reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05)+NoLegend()
#
#
HE_PeakLSI_seurat_type$tmp <- "tmp"
#
# 可以更换不同pvalues的值的结果
# 
p0.001 <- read.csv("./p0.001.cat.bed",header = F)
head(p0.001)
length(p0.001$V1) # 2331190
length(unique(p0.001$V1)) # 896254
# 
p0.0001 <- read.csv("./p0.0001.cat.bed",header = F)
head(p0.0001)
length(p0.0001$V1) # 1358910
length(unique(p0.0001$V1)) # 757278
#
files2 <- list.files('./marker_peaks_individual_p0.0001/',pattern = ".txt")
files2 <- unlist(strsplit(files2,"_m"))[seq(1,2*131,2)]
files2 <- paste("HE_",files2,sep = "")
files2
files <- list.files('./marker_peaks_individual_p0.0001/',pattern = ".txt")
files <- paste0("./marker_peaks_individual_p0.0001/",files)
files
#
#
library(ggplot2)
#
for (i in 1:length(files)) {
  HE_PeakLSI_seurat_type@active.ident <- as.factor(HE_PeakLSI_seurat_type$tmp)
  Idents(HE_PeakLSI_seurat_type,cells=read.csv(files[i],header = F)$V1) <- files2[i]
  plot <- DimPlot(HE_PeakLSI_seurat_type,reduction = "UMAP",
                  cells.highlight = read.csv(files[i],header = F)$V1,sizes.highlight=0.2,
                  shuffle = T,label = T,raster = F,alpha = 0.05)+NoLegend()
  ggsave(paste("./p0.0001_show/",files2[i],".png",sep = ""),plot=plot,
         device="png",dpi=100,units = "cm",width = 20,height = 20)
}
#
#
#
#
######################################################################### #
######################################################################## #
######################################################################### #
#
un_marker_peak <- setdiff(Cells(HE_PeakLSI_seurat_type),unique(p0.0001$V1))
length(un_marker_peak)
head(un_marker_peak)
#
table(HE_PeakLSI_seurat_type$peak_clusters_0.8)
table(HE_PeakLSI_seurat_type$peak_clusters_1)
table(HE_PeakLSI_seurat_type$peak_clusters_2)
#
library(dbplyr)
raw_meta.tmp <- subset(raw_meta, cell %in% un_marker_peak)
head(raw_meta.tmp)
#
table(raw_meta.tmp$peak_clusters_1)
barplot(table(raw_meta.tmp$peak_clusters_1))
xx1 <- as.data.frame(table(raw_meta.tmp$peak_clusters_1))
xx2 <- as.data.frame(table(raw_meta$peak_clusters_1))
colnames(xx1) <- c("Var1","Fraq_overlap")
#
xx3 <- merge(xx2,xx1,by="Var1", all = TRUE)
xx3 <- replace(xx3, is.na(xx3), 0)
xx3
xx3$ratio <- xx3$Fraq_overlap/xx3$Freq
xx3
tmpX <- 1/sum(xx3$ratio)
xx3$ratio <- tmpX*(xx3$ratio)
#
barplot(xx3$ratio,names.arg =0:31)
#
#
barplot(xx3$ratio,names.arg =0:31)
#
target_Cluster <- read.csv("./marker_peaks_individual_p0.0001/C1.11_marker_peaks.txt",header = F)
raw_meta.tmp <- subset(raw_meta, cell %in% target_Cluster$V1)
head(raw_meta.tmp)
dim(raw_meta.tmp)
#
table(raw_meta.tmp$peak_clusters_1)
barplot(table(raw_meta.tmp$peak_clusters_1))
xx1 <- as.data.frame(table(raw_meta.tmp$peak_clusters_1))
xx2 <- as.data.frame(table(raw_meta$peak_clusters_1))
colnames(xx1) <- c("Var1","Fraq_overlap")
#
xx3 <- merge(xx2,xx1,by="Var1", all = TRUE)
xx3 <- replace(xx3, is.na(xx3), 0)
#
xx3$ratio <- xx3$Fraq_overlap/xx3$Freq
head(xx3)
tmpX <- 1/sum(xx3$ratio)
xx3$ratio <- tmpX*(xx3$ratio)
#
barplot(xx3$ratio,names.arg =0:31)
#
#
#
sample_list <- list.files('./marker_peaks_individual_p0.0001/',pattern = ".txt")
sample_list <- unlist(strsplit(sample_list,"_m"))[seq(1,2*131,2)]
sample_list
#
#
ratio_value <- c()
for (i in 1:131) {
  target_Cluster <- read.csv(paste("./marker_peaks_individual_p0.0001/",sample_list[i],"_marker_peaks.txt",sep = ""),
                             header = F)
  raw_meta.tmp <- subset(raw_meta, cell %in% target_Cluster$V1)
  xx1 <- as.data.frame(table(raw_meta.tmp$peak_clusters_1))
  xx2 <- as.data.frame(table(raw_meta$peak_clusters_1))
  colnames(xx1) <- c("Var1","Fraq_overlap")
  xx3 <- merge(xx2,xx1,by="Var1", all = TRUE)
  rownames(xx3) <- xx3$Var1
  xx3 <- xx3[as.character(0:31),]
  xx3 <- replace(xx3, is.na(xx3), 0)
  xx3$ratio <- xx3$Fraq_overlap/xx3$Freq
  tmpX <- 1/sum(xx3$ratio)
  xx3$ratio <- tmpX*(xx3$ratio)
  ratio_value <- cbind(ratio_value,xx3$ratio)
}
#
ratio_value <- as.data.frame(ratio_value)
colnames(ratio_value) <- sample_list
rownames(ratio_value) <- as.character(xx3$Var1)
#
head(ratio_value)
# 
raw_meta.tmp <- subset(raw_meta, cell %in% un_marker_peak);xx1 <- as.data.frame(table(raw_meta.tmp$peak_clusters_1));xx2 <- as.data.frame(table(raw_meta$peak_clusters_1))
colnames(xx1) <- c("Var1","Fraq_overlap")
xx3 <- merge(xx2,xx1,by="Var1", all = TRUE);xx3 <- replace(xx3, is.na(xx3), 0);xx3$ratio <- xx3$Fraq_overlap/xx3$Freq
tmpX <- 1/sum(xx3$ratio)
xx3$ratio <- tmpX*(xx3$ratio)
barplot(xx3$ratio,names.arg =0:31)
xx3
#
ratio_value$universal <- xx3$ratio
#
pheatmap::pheatmap(ratio_value,cluster_rows = F,cluster_cols = F)
pheatmap::pheatmap(ratio_value,cluster_rows = T,cluster_cols = F)
pheatmap::pheatmap(ratio_value,cluster_rows = T,cluster_cols = T)
#
ID_rank <- read.csv("celltype.color.txt",sep = "\t")
head(ID_rank)
intersect(ID_rank$Subtype_ID_Num,colnames(ratio_value))
ID_rank <- c("universal",ID_rank$Subtype_ID_Num)
#
ratio_value2 <- ratio_value
ratio_value2 <- t(ratio_value2)
ratio_value2 <- ratio_value2[ID_rank,]
#
pheatmap::pheatmap(ratio_value2,cluster_rows = F,cluster_cols = T,colorRampPalette(c("white", "darkcyan"))(100)[0:80])
pheatmap::pheatmap(ratio_value2,cluster_rows = F,cluster_cols = F,colorRampPalette(c("white", "darkcyan"))(100)[0:80])
pheatmap::pheatmap(t(ratio_value2),cluster_rows = T,cluster_cols = T,colorRampPalette(c("white", "darkcyan"))(100)[0:80])
pheatmap::pheatmap(t(ratio_value2),cluster_rows = T,cluster_cols = F,colorRampPalette(c("white", "darkcyan"))(100)[0:80])
#
p <- pheatmap::pheatmap(ratio_value2,cluster_rows = T,cluster_cols = T,colorRampPalette(c("white", "darkcyan"))(100)[0:80])
p
#
row_order <- p$tree_row$order
ordered_rows <- rownames(ratio_value2)[row_order]
col_order <- p$tree_col$order
ordered_cols <- colnames(ratio_value2)[col_order]
#
ratio_value2_tmp <- ratio_value2[ordered_rows,ordered_cols]
write.csv(ratio_value2_tmp,file = "HE_peak_matrix_clusteroder.csv")
#
ratio_value3 <- read.csv("./HE_peak_matrix_clusteroder_order_manual.csv",
                         row.names = 1,sep = ",",header = T)
#
pheatmap::pheatmap(ratio_value3,cluster_rows = F,cluster_cols = F,colorRampPalette(c("white", "darkcyan"))(100)[0:80])
#
#
#
#
#
#Idents(HE_PeakLSI_seurat_type,cells=un_marker_peak) <- "un_marker_peak"
#
#
HE_PeakLSI_seurat_type@active.ident <- as.factor(HE_PeakLSI_seurat_type$peak_clusters_1)
levels(HE_PeakLSI_seurat_type) <- sample(0:31,32)
DimPlot(HE_PeakLSI_seurat_type,reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05)+NoLegend()
#
#
#
#
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="0"),]$cell) <- "Universal_peaks"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="1"),]$cell) <- "Mesoderm"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="2"),]$cell) <- "Epithelial_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="3"),]$cell) <- "Immune_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="4"),]$cell) <- "Endothelial_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="5"),]$cell) <- "Neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="6"),]$cell) <- "Neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="7"),]$cell) <- "PNS_neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="8"),]$cell) <- "Hepatocyes"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="9"),]$cell) <- "Neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="10"),]$cell) <- "Adrenocortical_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="11"),]$cell) <- "PNS_glia"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="12"),]$cell) <- "Epithelial_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="13"),]$cell) <- "Mesoderm"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="14"),]$cell) <- "Muscle_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="15"),]$cell) <- "Erythroid_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="16"),]$cell) <- "Epithelial_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="17"),]$cell) <- "Epithelial_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="18"),]$cell) <- "Trophoblast_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="19"),]$cell) <- "Neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="20"),]$cell) <- "Autonomic neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="21"),]$cell) <- "Neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="22"),]$cell) <- "Kidney"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="23"),]$cell) <- "Cardiomyocytes"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="24"),]$cell) <- "Pericytes"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="25"),]$cell) <- "Megakaryocyte"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="26"),]$cell) <- "Neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="27"),]$cell) <- "Immune_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="28"),]$cell) <- "Neurons"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="29"),]$cell) <- "Stem_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="30"),]$cell) <- "Immune_cells"
Idents(HE_PeakLSI_seurat_type,raw_meta[which(raw_meta$peak_clusters_1=="31"),]$cell) <- "Universal_peaks"
#
DimPlot(HE_PeakLSI_seurat_type,reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.1)+NoLegend()
#
Idents(HE_PeakLSI_seurat_type,un_marker_peak) <- "Universal_peaks"
#
DimPlot(HE_PeakLSI_seurat_type,reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05)+NoLegend()
#
#
#
HE_PeakLSI_seurat_type_sub <- subset(HE_PeakLSI_seurat_type,idents=c("Mesoderm","Muscle_cells","Pericytes"))
DimPlot(HE_PeakLSI_seurat_type_sub,reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05)+NoLegend()
#
HE_PeakLSI_seurat_type_sub$UMAP_1 <- HE_PeakLSI_seurat_type_sub@reductions$UMAP@cell.embeddings[,1]
HE_PeakLSI_seurat_type_sub$UMAP_2 <- HE_PeakLSI_seurat_type_sub@reductions$UMAP@cell.embeddings[,2]
HE_PeakLSI_seurat_type_sub <- subset(HE_PeakLSI_seurat_type_sub,UMAP_2 < 4 & UMAP_1 > 5 & UMAP_1 < 13)
HE_PeakLSI_seurat_type_sub <- subset(HE_PeakLSI_seurat_type_sub,UMAP_2 < 3.5)
HE_PeakLSI_seurat_type_sub <- subset(HE_PeakLSI_seurat_type_sub,UMAP_1 > 5.3 & UMAP_1 < 11.5)
HE_PeakLSI_seurat_type_sub <- subset(HE_PeakLSI_seurat_type_sub,UMAP_2 < 3)
DimPlot(HE_PeakLSI_seurat_type_sub,reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.1)+NoLegend()
#
C6_cluster <- c(paste("C6.",1:17,sep = ""),"C7.1","C7.2")
#
for (i in 1:19) {
  target_Cluster <- read.csv(paste("./marker_peaks_individual_p0.0001/",C6_cluster[i],"_marker_peaks.txt",sep = ""),header = F)
  HE_PeakLSI_seurat_type_sub$tmp <- "tmp"
  HE_PeakLSI_seurat_type_sub@active.ident <- as.factor(HE_PeakLSI_seurat_type_sub$tmp)
  co_features <- intersect(target_Cluster$V1,Cells(HE_PeakLSI_seurat_type_sub))
  Idents(HE_PeakLSI_seurat_type_sub,cells=co_features) <- C6_cluster[i]
  plot <- DimPlot(HE_PeakLSI_seurat_type_sub,reduction = "UMAP",
                  cells.highlight = co_features,sizes.highlight=0.2,
                  shuffle = T,label = F,raster = F,alpha = 0.1)+NoLegend()+
    theme(axis.title.x = element_blank(),axis.title.y = element_blank())+  
    theme(axis.text.x=element_blank(),axis.text.y=element_blank())+
    theme(axis.ticks.y=element_blank(),axis.ticks.x=element_blank())+
    theme(axis.line.x=element_blank(),axis.line.y=element_blank())+
    theme(panel.background = element_rect( colour = "black", size = 0))+
    theme(panel.border = element_blank())
  #
  ggsave(paste("./Mesoderm_show2/",C6_cluster[i],".png",sep = ""),plot=plot,
         device="png",dpi=300,units = "cm",width = 10,height = 10)
}
#
#
#
#
DimPlot(HE_PeakLSI_seurat_type,reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05,group.by = "peak_clusters_2")+NoLegend()
#
head(raw_meta)
#
Idents(HE_PeakLSI_seurat_type,cells=raw_meta[which(raw_meta$peak_clusters_2=="47"),]$X) <- "Pancreatic islets"
#
#
#
#
#
HE_PeakLSI_seurat_type$Peak_ID <- as.character(HE_PeakLSI_seurat_type@active.ident)
##
HE_PeakLSI_seurat_type@active.ident <- as.factor(HE_PeakLSI_seurat_type$Peak_ID)
table(HE_PeakLSI_seurat_type@active.ident)
table(HE_PeakLSI_seurat_type$Peak_ID)
#
color_set <- c("#DC5F36","#D464A0","#E78F3F","#B382CE","#AEE5A4","#2F6EAF","#90A27C",
               "#EAA0A0","#572B9B","#E4EE9E","#C4C48E","#667653","#98B6CB","#2A509C",
               "#887983","#2B5575","#46ADD1","#A83B9F","#C07C32","#D7E9F6")
#
DimPlot(HE_PeakLSI_seurat_type,reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05,cols = color_set)+NoLegend()
#

plot <- DimPlot(HE_PeakLSI_seurat_type,reduction = "UMAP",shuffle = T,label = T,raster = F,alpha = 0.05,pt.size = 0.00000000002,cols = color_set)+NoLegend()
plot
#
p <- DimPlot(HE_PeakLSI_seurat_type,cols = color_set,label = F,
             repel = T,pt.size = 0.00000000002,
             reduction = "UMAP",
             shuffle=T,raster=F,alpha = 0.1,
             raster.dpi = c(1312, 1312))+NoLegend()+
  theme(axis.title.x = element_blank(),axis.title.y = element_blank())+  
  theme(axis.text.x=element_blank(),axis.text.y=element_blank())+
  theme(axis.ticks.y=element_blank(),axis.ticks.x=element_blank())+
  theme(axis.line.x=element_blank(),axis.line.y=element_blank())+
  theme(panel.background = element_rect( colour = "black", size = 0))+
  theme(panel.border = element_blank())
p
##### 这个参数最好了
ggsave("HE.peak.UMAP3.png",plot=p,device="png",dpi=300,units = "cm",width = 20,height = 20)
#
DimPlot(subset(HE_PeakLSI_seurat_type,downsample=10),cols = color_set,label = F,
        repel = T,pt.size = 0.00000000002,
        reduction = "UMAP",
        shuffle=T,raster=F,alpha = 0.05,
        raster.dpi = c(1312, 1312))
#
HE_PeakLSI_seurat_type@active.ident <- as.factor(HE_PeakLSI_seurat_type$peak_clusters_1)
p <- DimPlot(HE_PeakLSI_seurat_type,label = F,
             repel = T,pt.size = 0.00000000002,
             reduction = "UMAP",
             shuffle=T,raster=F,alpha = 0.05,
             raster.dpi = c(1312, 1312))+NoLegend()+
  theme(axis.title.x = element_blank(),axis.title.y = element_blank())+  
  theme(axis.text.x=element_blank(),axis.text.y=element_blank())+
  theme(axis.ticks.y=element_blank(),axis.ticks.x=element_blank())+
  theme(axis.line.x=element_blank(),axis.line.y=element_blank())+
  theme(panel.background = element_rect( colour = "black", size = 0))+
  theme(panel.border = element_blank())
#p
DimPlot(subset(HE_PeakLSI_seurat_type,downsample=100),label = T,
        repel = T,pt.size = 0.00000000002,
        reduction = "UMAP",
        shuffle=T,raster=F,alpha = 0.05,
        raster.dpi = c(1312, 1312))
##### 这个参数最好了
ggsave("./HE.peak.UMAP.clusterR1.png",plot=p,device="png",dpi=300,units = "cm",width = 20,height = 20)
#





