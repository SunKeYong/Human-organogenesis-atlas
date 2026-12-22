# Perform cell-type annotation 
# take the cells in White_blood_cells group as example
#
.libPaths("/home/sunkeyong/R/x86_64-pc-linux-gnu-library/4.4")
library(GenomicRanges)
library(ArchR) 
library(Seurat) 
library(dplyr)
library(GenomeInfoDb)
library(ensembldb)
library(ggplot2)
library(patchwork)
set.seed(1234)
addArchRThreads(threads = 8)
library(BSgenome) 
#
addArchRGenome("hg38")
addArchRThreads(threads = 16) 
#
setwd("./Celltype_annotation")
#
#
inputFiles <- c("./White_blood_cells.sort.bed.gz")
names(inputFiles) <- c("White_blood_cells")
#
#
#
ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  minTSS = 1, #Dont set this too high because you can always increase later
  minFrags = 100, 
  addTileMat = TRUE,
  addGeneScoreMat = TRUE
)
#
#
proj_WBC <- ArchRProject(
  ArrowFiles = ArrowFiles, 
  outputDirectory = "WBC",
  copyArrows = TRUE
)
#

addArchRThreads(threads = 20) 
# 
proj_WBC <- addIterativeLSI(
  ArchRProj = proj_WBC,
  useMatrix = "TileMatrix", 
  name = "IterativeLSI", 
  iterations = 3, 
  sampleCellsPre = 20000,
  clusterParams = list( #See Seurat::FindClusters
    resolution = c(2,3), 
    sampleCells = 20000, 
    n.start = 10,
    maxClusters = 100), 
  corCutOff = 0.6,
  UMAPParams = list(n_neighbors = 40, min_dist = 0.4, metric = "cosine", verbose = FALSE,
                    fast_sgd = TRUE),
  nPlot = 20000,
  varFeatures = 100000, 
  dimsToUse = 1:50
)
#
#
#
meta <- read.csv("White_blood_cells_index.csv")
head(meta)
rownames(meta) <- meta$barcode
#
dim(proj_WBC@cellColData)
proj_WBC$cells <- unlist(strsplit(proj_WBC$cellNames,"#"))[seq(2,2*dim(proj_WBC@cellColData)[1],2)]
head(proj_WBC$cells)
#
meta_tmp <- meta[proj_WBC$cells,] 
head(meta_tmp)
dim(meta_tmp)
#
proj_WBC$embryo <- as.character(meta_tmp$embryo)
proj_WBC$stage <- as.character(meta_tmp$stage)
proj_WBC$batch <- as.character(meta_tmp$batch)
#
proj_WBC <- addHarmony(
  ArchRProj = proj_WBC,
  reducedDims = "IterativeLSI",
  name = "Harmony",
  dimsToUse = 2:50,
  groupBy = "batch"
)
#
#
proj_WBC <- addClusters(
  input = proj_WBC,
  reducedDims = "Harmony",
  method = "Seurat",
  name = "Clusters_03",
  resolution = 0.3,
  maxClusters = 100
)
#
proj_WBC <- addClusters(
  input = proj_WBC,
  reducedDims = "Harmony",
  method = "Seurat",
  name = "Clusters_05",
  resolution = 0.5,
  maxClusters = 100
)
#
proj_WBC <- addClusters(
  input = proj_WBC,
  reducedDims = "Harmony",
  method = "Seurat",
  name = "Clusters_1",
  resolution = 1,
  maxClusters = 100
)
#
proj_WBC <- addClusters(
  input = proj_WBC,
  reducedDims = "Harmony",
  method = "Seurat",
  name = "Clusters_2",
  resolution = 2,
  maxClusters = 100
)
#
proj_WBC <- addClusters(
  input = proj_WBC,
  reducedDims = "Harmony",
  method = "Seurat",
  name = "Clusters_3",
  resolution = 3,
  maxClusters = 100
)
#
proj_WBC <- addUMAP(
  ArchRProj = proj_WBC, 
  reducedDims = "Harmony", 
  name = "UMAP", 
  nNeighbors = 30, 
  minDist = 0.5, 
  metric = "cosine"
)
#
plotEmbedding(ArchRProj = proj_WBC, colorBy = "cellColData", name = "Sample", embedding = "UMAP")
plotEmbedding(ArchRProj = proj_WBC, colorBy = "cellColData", name = "Clusters_05", embedding = "UMAP")
plotEmbedding(ArchRProj = proj_WBC, colorBy = "cellColData", name = "Clusters_1", embedding = "UMAP")
plotEmbedding(ArchRProj = proj_WBC, colorBy = "cellColData", name = "embryo", embedding = "UMAP")
#
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "PTPRC", 
                      upstream = 20000,downstream = 160000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$PTPRC)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "CD3E", 
                      upstream = 20000,downstream = 160000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$CD3E)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "CD8B", 
                      upstream = 120000,downstream = 16000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$CD8B)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "SOX6", 
                      upstream = 220000,downstream = 360000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$SOX6)
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "SALL1", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$SALL1)
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "MITF", 
                      upstream = 80000,downstream = 320000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$MITF)
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "TPSAB1", 
                      upstream = 80000,downstream = 80000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$TPSAB1)
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "MAFB", 
                      upstream = 80000,downstream = 80000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$MAFB)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "NKX2-1", 
                      upstream = 80000,downstream = 80000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$`NKX2-1`)
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "TCF7", 
                      upstream = 80000,downstream = 80000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$TCF7)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "NCR1", 
                      upstream = 80000,downstream = 80000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$NCR1)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "CD19", 
                      upstream = 20000,downstream = 20000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$CD19)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "CD79A", 
                      upstream = 20000,downstream = 20000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$CD79A)
#
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "CD34", 
                      upstream = 20000,downstream = 20000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$CD34)
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "RORC", 
                      upstream = 20000,downstream = 20000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$RORC)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_1", geneSymbol = "RORC", 
                      upstream = 20000,downstream = 20000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$RORC)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_1", geneSymbol = "TENM1", 
                      upstream = 320000,downstream = 120000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$TENM1)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_1", geneSymbol = "CD3D", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$CD3D)
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_1", geneSymbol = "CLEC9A", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$CLEC9A)
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_1", geneSymbol = "EPCAM", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 200,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$EPCAM)
#
#
#
load("pups_E11_seurat.RData")
load("pups_E12_seurat.RData")
load("pups_E13_seurat.RData")
load("pups_E14_seurat.RData")
#
#
RNA_data <- merge(x=pups_E11_seurat,y=c(pups_E11_seurat,pups_E11_seurat,pups_E11_seurat))
#
RNA_data
table(RNA_data$major_tra)
#
RNA_data@active.ident <- as.factor(RNA_data$major_tra)
RNA_data.sub <- subset(RNA_data,idents=c("B_cells","T_cells","White_blood_cells","Mast_cells"))
RNA_data.sub
#
rm(RNA_data)
rm(pups_E11_seurat)
rm(pups_E12_seurat)
rm(pups_E13_seurat)
rm(pups_E14_seurat)
#
RNA_data.sub
#
RNA_data.sub <- NormalizeData(object = RNA_data.sub)
RNA_data.sub <- FindVariableFeatures(object = RNA_data.sub)
RNA_data.sub <- ScaleData(object = RNA_data.sub)
RNA_data.sub <- RunPCA(object = RNA_data.sub)
RNA_data.sub <- FindNeighbors(object = RNA_data.sub, dims = 1:30)
#RNA_data.sub <- FindClusters(object = RNA_data.sub)
RNA_data.sub <- RunUMAP(object = RNA_data.sub, dims = 1:30)
DimPlot(object = RNA_data.sub, reduction = "umap")
DimPlot(object = RNA_data.sub, reduction = "umap",group.by = "cell_type",label = T,repel = T)+NoLegend()
#
#
proj_WBC <- addGeneIntegrationMatrix(
  ArchRProj = proj_WBC, 
  useMatrix = "GeneScoreMatrix",
  matrixName = "GeneIntegrationMatrix",
  reducedDims = "Harmony",
  seRNA = RNA_data.sub,
  addToArrow = F,
  force= TRUE,
  sampleCellsATAC = 100000,
  sampleCellsRNA = 100000,
  dimsToUse = 1:50,
  scaleDims = NULL,
  corCutOff = 0.75,
  groupRNA = "cell_type",
  nameCell = "predictedCell",
  nameGroup = "predictedGroup",
  nameScore = "predictedScore")
#
plotEmbedding(ArchRProj = proj_WBC, colorBy = "cellColData", name = "predictedGroup", embedding = "UMAP")
#
markersGS <- getMarkerFeatures(
  ArchRProj = proj_WBC, 
  useMatrix = "GeneScoreMatrix", 
  groupBy = "Clusters_05",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)
markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.01 & Log2FC >= 1.25")
markerList$C1
markerList$C11
markerList$C12
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "LRRC27", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 50,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$LRRC27)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "NFIB", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 50,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$NFIB)
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_05", geneSymbol = "OLFM1", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 50,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$OLFM1)
#
plotGroups(ArchRProj = proj_WBC, groupBy = "Clusters_05", colorBy = "cellColData", name = "TSSEnrichment",plotAs = "violin",alpha = 0.4,baseSize = 10,addBoxPlot = TRUE)
plotGroups(ArchRProj = proj_WBC, groupBy = "Clusters_05", colorBy = "cellColData", name = "log10(nFrags)",plotAs = "violin",alpha = 0.4,baseSize = 10,addBoxPlot = TRUE)
#
#
#
#
#
#
#
x.num <- c(rep(1,25000000),rep(0,25000000),rep(2,25000000))
head(x.num)
x.num.sample <- cbind(sample(x.num,length(proj_WBC$cells)),
                      sample(x.num,length(proj_WBC$cells)),
                      sample(x.num,length(proj_WBC$cells)),
                      sample(x.num,length(proj_WBC$cells)),
                      sample(x.num,length(proj_WBC$cells)))
head(x.num.sample)
colnames(x.num.sample) <- c("F1","F2","F3","F4","F5")
rownames(x.num.sample) <- proj_WBC$cells
head(x.num.sample)
x.num.sample[1:5,1:5]
#
H_WBC.seurat.type <- CreateSeuratObject(counts = t(x.num.sample), assay = "SPATAC", project = "E17.5", min.cells = 0, min.features = 0)
H_WBC.seurat.type
H_WBC.seurat.type <- NormalizeData(H_WBC.seurat.type, normalization.method = "LogNormalize", scale.factor = 10000)
H_WBC.seurat.type <- FindVariableFeatures(H_WBC.seurat.type, selection.method = "vst", nfeatures = 4)
H_WBC.seurat.type <- ScaleData(H_WBC.seurat.type, features = rownames(H_WBC.seurat.type))
variablegene <- VariableFeatures(object = H_WBC.seurat.type)
H_WBC.seurat.type <- RunPCA(H_WBC.seurat.type, features = variablegene,npcs =2,reduction.name = "UMAP_ArchR",reduction.key = "UMAP_ArchR")
H_WBC.seurat.type <- RunPCA(H_WBC.seurat.type, features = variablegene,npcs =2,reduction.name = "UMAP_SnapATAC2",reduction.key = "UMAP_SnapATAC2")
H_WBC.seurat.type
#
s.UMAP <- cbind(proj_WBC@embeddings$UMAP$df[,1],
                proj_WBC@embeddings$UMAP$df[,2])
#
rownames(s.UMAP ) <- proj_WBC$cells
colnames(s.UMAP ) <- c("UMAPArchR_1","UMAPArchR_2")
H_WBC.seurat.type@reductions$UMAP_ArchR@cell.embeddings <- s.UMAP 
#
H_WBC.seurat.type$sample <- as.character(proj_WBC$Sample)
#
###########################################################################
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",group.by = "sample",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
#
#
H_WBC.seurat.type$predictedGroup <- as.character(proj_WBC$predictedGroup)
#
#
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",group.by = "predictedGroup",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
#
H_WBC.seurat.type$ArchR_Clusters_1 <- proj_WBC$Clusters_1
H_WBC.seurat.type$ArchR_Clusters_05 <- proj_WBC$Clusters_05
H_WBC.seurat.type$ArchR_Clusters_2 <- proj_WBC$Clusters_2
H_WBC.seurat.type$ArchR_Clusters_3 <- proj_WBC$Clusters_3
#
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",group.by = "ArchR_Clusters_1",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
#
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",group.by = "ArchR_Clusters_2",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
#
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",group.by = "ArchR_Clusters_3",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
#
View(table(H_WBC.seurat.type$ArchR_Clusters_1,H_WBC.seurat.type$predictedGroup))
#
#
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "Clusters_1",
                      geneSymbol = "IRF8", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 50,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$IRF8)
#
#
H_WBC.seurat.type@active.ident <- as.factor(H_WBC.seurat.type$ArchR_Clusters_1)
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C1"="Microglia")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C2"="Border-associated macrophages")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C3"="Border-associated macrophages")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C4"="Border-associated macrophages")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C5"="Kupffer cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C6"="Border-associated macrophages")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C7"="Osteoclasts")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C8"="Kupffer cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C9"="Kupffer cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C10"="Low_quality cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C11"="Unknown cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C12"="Unknown cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C13"="Natural killer cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C14"="T cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C15"="Plasmacytoid dendritic cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C16"="B cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C17"="Haematopoietic stem and progenitor cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C18"="Haematopoietic stem and progenitor cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C19"="Mast cells")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C20"="Haematopoietic stem and progenitor cells (Mpo+)")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C21"="Monocytes")
H_WBC.seurat.type <- RenameIdents(H_WBC.seurat.type,"C22"="Monocytes")
#
H_WBC.seurat.type$Defined_ID <- as.character(H_WBC.seurat.type@active.ident)
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",group.by = "Defined_ID",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
#
#
H_WBC.seurat.type2 <- H_WBC.seurat.type
H_WBC.seurat.type2@active.ident <- as.factor(H_WBC.seurat.type2$predictedGroup)
table(H_WBC.seurat.type2@active.ident)
Cells(subset(H_WBC.seurat.type2,idents=c("Conventional dendritic cells")))
#
Idents(H_WBC.seurat.type,
       cells=Cells(subset(H_WBC.seurat.type2,
                          idents=c("Conventional dendritic cells")))) <- "Conventional dendritic cells"
#
H_WBC.seurat.type$Defined_ID <- as.character(H_WBC.seurat.type@active.ident)
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",group.by = "Defined_ID",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
#
#
color.use <- c("#00BFFF","#ABD9E9","#B3EE3A","#E6AB02","#48D1CC", # 1-5
               "#99CCCC","#D9D9D9","#FDCDAC","#FF00CC","#F4CAE4", # 6-10
               "#1A9850","#9933CC","#B3E2CD","#87CEFA","#999999") # 11-15
table(H_WBC.seurat.type$Defined_ID)
names(table(H_WBC.seurat.type$Defined_ID))
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",
        cols=color.use,group.by = "Defined_ID",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",
        cols=color.use,group.by = "Defined_ID",
        label = T,repel = F,raster = T)
#
#
H_WBC.seurat.type@active.ident <- as.factor(H_WBC.seurat.type$Defined_ID)
p <- DimPlot(H_WBC.seurat.type,
             cols = color.use,label = F,repel = T,pt.size = 0.00003,reduction = "UMAP_ArchR",
             shuffle=T,raster=F,raster.dpi = c(1512, 1512))+NoLegend()+
  theme(axis.title.x = element_blank(),axis.title.y = element_blank())+  
  theme(axis.text.x=element_blank(),axis.text.y=element_blank())+
  theme(axis.ticks.y=element_blank(),axis.ticks.x=element_blank())+
  theme(axis.line.x=element_blank(),axis.line.y=element_blank())+
  theme(panel.background = element_rect( colour = "black", size = 0))+
  theme(panel.border = element_blank())
p
ggsave("./H_WBC.png",plot=p,device="png",dpi=600,units = "cm",width = 15,height = 15)
ggsave("./H_WBC2.png",plot=p,device="png",dpi=900,units = "cm",width = 10,height = 10)
#
#
DimPlot(object = RNA_data.sub, reduction = "umap",group.by = "cell_type",label = T,repel = T)+NoLegend()
table(RNA_data.sub$cell_type)
names(table(RNA_data.sub$cell_type))
#
#
DimPlot(H_WBC.seurat.type,reduction = "UMAP_ArchR",group.by = "predictedGroup",
        label = T,repel = F,raster = F,raster.dpi=c(1512, 1512))+NoLegend()
#
p <- plotBrowserTrack(ArchRProj = proj_WBC, groupBy = "predictedGroup",
                      geneSymbol = "CLEC9A", 
                      upstream = 120000,downstream = 120000,scCellsMax = 500,
                      minCells = 50,maxCells = 3500,ylim = c(0.01,0.9999999),)
grid::grid.newpage()
grid::grid.draw(p$CLEC9A)
#
save.image("Human_WBC.RData")
#