setwd("./ArchR_motif_enriched")
#
#
.libPaths("/home/sunkeyong/R/x86_64-pc-linux-gnu-library/4.4")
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
addArchRThreads(threads = 2) 
#CNS_NOE_sub2.ArchR.bed.gz
#

ArrowFiles <- c("input.arrow")
#
#
#
addArchRThreads(threads = 8)
#
proj.HE <- ArchRProject(
  ArrowFiles = ArrowFiles, 
  outputDirectory = "HE_ArchR_output",
  copyArrows = T
)
proj.HE
#
#
#
#
proj.HE$Barcodes <- unlist(strsplit(proj.HE$cellNames,"#"))[seq(2,2*length(proj.HE$cellNames),2)]
#
head(proj.HE$Barcodes)
#
proj.HE$Main_ID_Num <- unlist(strsplit(proj.HE$Barcodes,".",fixed=T))[seq(1,2*length(proj.HE$Barcodes),2)]
proj.HE$subtype_ID_Num <- unlist(strsplit(proj.HE$Barcodes,"_"))[seq(1,3*length(proj.HE$Barcodes),3)]
#
#
#
HOPA_Peak_from_snap <- read.csv("human_keep_Final.bed",sep = "\t",header = )
head(HOPA_Peak_from_snap)
peaks <- makeGRangesFromDataFrame(HOPA_Peak_from_snap, seqnames = "chr", start.field = "ArchR_start", end.field = "end")
peaks
#
addArchRThreads(threads = 8)
#
proj.HE <- addPeakSet(ArchRProj =proj.HE, peakSet = peaks,force=TRUE)
#
proj.HE <- addPeakMatrix(proj.HE,  ceiling = 6, force = T) ### counts的最大值需要考虑一下 ！！！ 可以再弄几个测试一下
#
#
#
addArchRThreads(threads = 8)
#
library(BSgenome.Hsapiens.UCSC.hg38)
proj.HE <- addGroupCoverages(ArchRProj = proj.HE,groupBy = "celltype_ID_Num",minCells = 300,maxCells = 10500,maxFragments = 35 * 10^10,minReplicates = 2,maxReplicates = 5,sampleRatio = 0.8,useLabels=F,force = TRUE)
#
proj.HE <- addMotifAnnotations(ArchRProj = proj.HE, motifSet = "cisbp", name = "Motif",force = TRUE)
proj.HE <- addBgdPeaks(proj.HE)

#
proj.HE <- addDeviationsMatrix(ArchRProj = proj.HE, peakAnnotation = "Motif",force = TRUE)#

#
#
#
############ ######   ######  ######  ##
#
# peaks
# 
PWMatrixToProbMatrix <- function(x){
  if (class(x) != "PWMatrix") stop("x must be a TFBSTools::PWMatrix object")
  m <- (exp(as(x, "matrix"))) * TFBSTools::bg(x)/sum(TFBSTools::bg(x))
  m <- t(t(m)/colSums(m))
  m
}
#
#
######################
# 
C1.18 <- read.csv("/C1.18_marker_peaks.bed",sep = "\t",header = F)
C1.18_ArchR <- makeGRangesFromDataFrame(C1.18, seqnames = "V1", start.field = "V2", end.field = "V3")
C1.18_motif <- customEnrichment(ranges = C1.18_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C2.18 <- read.csv("/C2.18_marker_peaks.bed",sep = "\t",header = F)
C2.18_ArchR <- makeGRangesFromDataFrame(C2.18, seqnames = "V1", start.field = "V2", end.field = "V3")
C2.18_motif <- customEnrichment(ranges = C2.18_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C3.1 <- read.csv("/C3.1_marker_peaks.bed",sep = "\t",header = F)
C3.1_ArchR <- makeGRangesFromDataFrame(C3.1, seqnames = "V1", start.field = "V2", end.field = "V3")
C3.1_motif <- customEnrichment(ranges = C3.1_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C4.6 <- read.csv("/C4.6_marker_peaks.bed",sep = "\t",header = F)
C4.6_ArchR <- makeGRangesFromDataFrame(C4.6, seqnames = "V1", start.field = "V2", end.field = "V3")
C4.6_motif <- customEnrichment(ranges = C4.6_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C5.1 <- read.csv("/C5.1_marker_peaks.bed",sep = "\t",header = F)
C5.1_ArchR <- makeGRangesFromDataFrame(C5.1, seqnames = "V1", start.field = "V2", end.field = "V3")
C5.1_motif <- customEnrichment(ranges = C5.1_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C6.2 <- read.csv("/C6.2_marker_peaks.bed",sep = "\t",header = F)
C6.2_ArchR <- makeGRangesFromDataFrame(C6.2, seqnames = "V1", start.field = "V2", end.field = "V3")
C6.2_motif <- customEnrichment(ranges = C6.2_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C7.2 <- read.csv("/C7.2_marker_peaks.bed",sep = "\t",header = F)
C7.2_ArchR <- makeGRangesFromDataFrame(C7.2, seqnames = "V1", start.field = "V2", end.field = "V3")
C7.2_motif <- customEnrichment(ranges = C7.2_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C8.15 <- read.csv("/C8.15_marker_peaks.bed",sep = "\t",header = F)
C8.15_ArchR <- makeGRangesFromDataFrame(C8.15, seqnames = "V1", start.field = "V2", end.field = "V3")
C8.15_motif <- customEnrichment(ranges = C8.15_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C9.6 <- read.csv("/C9.6_marker_peaks.bed",sep = "\t",header = F)
C9.6_ArchR <- makeGRangesFromDataFrame(C9.6, seqnames = "V1", start.field = "V2", end.field = "V3")
C9.6_motif <- customEnrichment(ranges = C9.6_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C10.2 <- read.csv("/C10.2_marker_peaks.bed",sep = "\t",header = F)
C10.2_ArchR <- makeGRangesFromDataFrame(C10.2, seqnames = "V1", start.field = "V2", end.field = "V3")
C10.2_motif <- customEnrichment(ranges = C10.2_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
# 
C11.1 <- read.csv("/C11.1_marker_peaks.bed",sep = "\t",header = F)
C11.1_ArchR <- makeGRangesFromDataFrame(C11.1, seqnames = "V1", start.field = "V2", end.field = "V3")
C11.1_motif <- customEnrichment(ranges = C11.1_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
#
#
##### # # # # #
head(C1.18_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C1.18_motif$feature[2]]]
pwm
#
ppm <- PWMatrixToProbMatrix(pwm)
ppm
library(ggseqlogo)
plot <- ggseqlogo(ppm, method = "bits")
plot
#
#save.image("Human.MA2.RData")
#
head(C1.18_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C1.18_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C1.18_motif_TFAP2C.pdf
#
#
head(C2.18_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C2.18_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C2.18_motif_SOX4.pdf
#
head(C3.1_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C3.1_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C3.1_motif_GATA1.pdf
#
head(C4.6_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C4.6_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C4.6_motif_MSX2.pdf
#
head(C5.1_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C5.1_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C5.1_motif_HNF4A.pdf
#
head(C6.2_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C6.2_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C6.2_motif_MEF2D.pdf
#
#
head(C7.2_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C7.2_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C7.2_motif_MYF5.pdf
#
head(C8.15_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C8.15_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C8.15_motif_DLX4.pdf
#
head(C9.6_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C9.6_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C9.6_motif_PHOX2A.pdf
#
head(C10.2_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C10.2_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C10.2_motif_SPIB.pdf
#
head(C11.1_motif)
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[C11.1_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# C11.1_motif_SOX9.pdf
# save.image("Human.MA2.RData")
#
#
#
#
#
#
Apes <- read.csv("Evo447_Apes.sort.bed",sep = "\t",header = F)
head(Apes)
Apes_ArchR <- makeGRangesFromDataFrame(Apes, seqnames = "V1", start.field = "V2", end.field = "V3")
Apes_motif <- customEnrichment(ranges = Apes_ArchR, matches = getMatches(proj.HE),bgdPeaks = getBgdPeaks(proj.HE, force=TRUE))
#
Apes_motif
head(Apes_motif)
#
pwm <- getPeakAnnotation(proj.HE, "Motif")$motifs[[Apes_motif$feature[1]]]
ppm <- PWMatrixToProbMatrix(pwm)
ggseqlogo(ppm, method = "bits")
# Apes_motif_SOX9.pdf
# save.image("Human.MA2.RData")
#
write.table(Apes_motif,file = "Apes_motif.csv",
            quote = F, sep = "\t",col.names = T,row.names = F )

#
#
#
#