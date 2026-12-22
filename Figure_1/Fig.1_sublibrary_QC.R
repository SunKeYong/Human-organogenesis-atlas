#Pre analysis all sublibrary and calculate TSS enrichment, doublets scores and etc 
# Get valid and high-quality barcodes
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
# using hg38 annotation
addArchRGenome("hg38")
#
#
# input sublibrary fragment bed files of SPATAC-seq
inputFiles <- c("pathway/Sublibrary_Sample.list.bed.gz")
names(inputFiles) <- c("Sublibrary_Sample.list")
#
#
ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  minTSS = 4, 
  minFrags = 1000, 
  addTileMat = TRUE,
  addGeneScoreMat = FALSE
)
#
doubScores <- addDoubletScores(
    input = ArrowFiles,
    k = 10, 
    knnMethod = "UMAP", #R
    LSIMethod = 1
)
#