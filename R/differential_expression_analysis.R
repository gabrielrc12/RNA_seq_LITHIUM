#Load packages

library(rstudioapi, quietly = TRUE)
library(DESeq2, quietly = TRUE)
library(pheatmap, quietly = TRUE)
library(EnhancedVolcano, quietly = TRUE)
library("org.Hs.eg.db", quietly = TRUE, character.only = TRUE)
library("BiocParallel", quietly = TRUE)
library(ggplot2, quietly = TRUE)

#Paths

workingD <- rstudioapi::getActiveDocumentContext()$path 
setwd(dirname(workingD))
getwd()

# Sets of data to work with

allData <- FALSE
BDI <- FALSE
BDII <- TRUE


#Input

configfile <- "./config_file_2_DGE.txt"
dir_counts <- "./MadManic_725_indiv_RNA_counts_by_genes"

#Outputs

if (allData) {
  
   resDir <- "results_DGE/allData/"
   type <- "allData"
  
} else if (BDI) {
  
  resDir <- "results_DGE/BD_I/"
  type <- "BDI"
  
} else if (BDII) {
  
  resDir <- "results_DGE/BD_II/"
  type <- "BDII"
}
  
dir.create(resDir, recursive = TRUE, showWarnings = FALSE)

dispersionF <- paste0(resDir,"dispersion_", type, ".tiff")
ddsrawF <- paste0 (resDir, "raw_counts_", type, ".tsv")
ddsnormF <- paste0 (resDir, "normalizes_counts_", type, ".tsv")
PCAF <- paste0 (resDir, "PCA_", type, ".tiff")
PCA_nocovF <- paste0 (resDir, "PCA_nocov_", type, ".tiff")
PCAsig <- paste0 (resDir, "PCA_sig_", type, ".tiff")
MAplotF <- paste0 (resDir, "MA-Plot_", type, ".tiff")
genesTSV <- paste0 (resDir, "Genes_", type, ".tsv")
siggenesTSV <- paste0 (resDir, "Sig_Genes_", type, ".tsv")
volcanoF <- paste0 (resDir, "volcano_plot_", type, ".tiff")
heatmapF <- paste0 (resDir, "heatmaptop25_", type, ".png")


cutoff <- 0.05 #significance


#Load metadata

SampleData <- read.table(
  configfile,
  header = TRUE, 
  sep = "\t", 
  stringsAsFactors = FALSE,
  colClasses = c("character", "character", "factor", "factor",
                  "numeric","factor", "factor", "factor", "factor", 
                  "factor", "factor", "factor", "numeric","factor"))


#Substitute "-" for "_" in Response column 

SampleData$Response <- as.factor(gsub ("-", "_", SampleData$Response))

#Select the subset

if (BDI) {

  SampleData <- SampleData [SampleData$BD_subtipo == "BD_I",]

} else if (BDII) {
  
  SampleData <- SampleData [SampleData$BD_subtipo == "BD_II",]
  
}

# Check the Response column and metadata

sum(SampleData$Response =="Responder")
sum(SampleData$Response == "Non_responder")


str(SampleData)
dim(SampleData)
stopifnot(!any(duplicated(SampleData$Sample_name)))
stopifnot(!any(is.na(SampleData$Response)))

#Create DESeq2 object

data <- DESeqDataSetFromHTSeqCount(
  sampleTable = SampleData,
  directory   = dir_counts,
  design      = ~ Age + 
                  Sex + 
                  Wave + 
                  RIN + 
                  Ethnicity +
                  est_exposed + 
                  bzd_exposed + 
                  ap_exposed + 
                  ad_exposed +
                  #BD_subtipo + #if we use all the data
                   Response)

data$Response <- relevel(data$Response, ref = "Non_responder")


#Filter low count genes ( keep genes with at least 10 reads in 90% of samples) 

dim(data)

keep <- rowMeans((counts(data)) >= 10) >= 0.9

data<- data[keep, ]

dim(data)


#DESeq2dataset object

dds <- DESeq(data, 
            parallel = TRUE,  
            BPPARAM = SnowParam(4)) #Parallelizing 4 cores


# Plot PCA without covariates to see if data has outliers and correct it

vst_no_cov <- varianceStabilizingTransformation(dds, blind = TRUE)

mat_no_cov <- assay(vst_no_cov)

assay(vst_no_cov) <- mat_no_cov

title <- "Principal Component Analysis Plot (no covariates)"

p <- plotPCA(vst_no_cov, intgroup = "Response") +
  ggtitle(title)

tiff(filename = PCA_nocovF, units = "in", width = 5, height = 5, res = 300)
print(p)
invisible(dev.off())

# Plot dispersion per gene

tiff(filename = dispersionF, units="in", width=5, height=5, res=300) 
title <- "Per-gene dispersion estimates" 
plotDispEsts(dds, main=title) 
invisible(dev.off())

#Analysis Non_Responders vs. Responders 

res <- results(dds, contrast = c("Response", "Responder", "Non_responder"), 
               alpha = 0.05)
summary(res)

#Number of significant genes

sum(res$padj < cutoff, na.rm = TRUE)


#Save raw and normalized counts

dds_raw <- counts(dds, normalized=FALSE) 

dds_normalized <- counts(dds, normalized=TRUE)

write.table(dds_raw, file=ddsrawF, quote=FALSE,  
            sep = "\t", col.names=NA) 

write.table(dds_normalized, file=ddsnormF, quote=FALSE,  
            sep = "\t", col.names=NA)


#Get extra information about the genes

symbol <- mapIds(get("org.Hs.eg.db"), keys=row.names(res), 
                 column="SYMBOL",  
                 keytype="ENSEMBL", multiVals="first") #to obtain gene names 

# If genes have no symbol assign Ensembl ID

no_symbol <- is.na(symbol) | symbol == ""

symbol[no_symbol] <- rownames(res)[no_symbol]


description <- mapIds(get("org.Hs.eg.db"), keys=row.names(res), 
                      column="GENENAME", keytype="ENSEMBL",  
                      multiVals="first") #to obtain description

res$symbol <- symbol

res$description <- description 

res$FoldChange <- 2^res$log2FoldChange #Actual FoldChange



#Save genes and significant genes with new info

output_cols <- c("symbol", "description", "baseMean", "log2FoldChange",
                 "FoldChange","lfcSE", "stat", "pvalue", "padj")

write.table (res[ ,output_cols], file=genesTSV, quote=FALSE, sep="\t", col.names=NA)

sig_pval <- subset(res[ ,output_cols], res$pvalue < cutoff) 
write.table (sig_pval, file=siggenesTSV, quote=FALSE, sep="\t", col.names=NA)


#-------PLOTS--------

#PCA


vst <- varianceStabilizingTransformation(dds, blind = FALSE)
mat <- assay(vst)
mm <- model.matrix(~Response, colData(vst))
covariates <- model.matrix(~ Age + Sex + Wave + RIN + Ethnicity  +
                                est_exposed + bzd_exposed + ap_exposed + ad_exposed,
                                 # + BD_subtipo, #only with all data
                              colData(vst))[, -1]
  
mat <- limma::removeBatchEffect(mat, covariates = covariates,
                                  design=mm)

assay(vst) <- mat


tiff(filename = PCAF, units = "in", width = 5, height = 5, res = 300)
title <- "Principal Component Analysis Plot"
plotPCA(
  vst,
  intgroup = "Response") +
  ggtitle(title)
invisible(dev.off())

#MA-Plot

tiff(filename = MAplotF, units = "in", width = 5, height = 5, res = 300)
title <-  "MA_Plot"
plotMA(res, ylim = c(-2,2), alpha = 0.05, main = title, colSig = "salmon")
invisible(dev.off())

#---------- # NO run if you don't have significant genes -----------

significant <- subset(res, res$padj < cutoff)

significant <- significant[order(significant$padj), ]

sig_genes <- rownames(significant)


#PCA significant genes --- Run only if we have at least 2 sig genes


if (length(sig_genes) >= 2) {

  
  title <- paste0("PCA (", length(sig_genes), " significant genes)")
  
  p_sig <- plotPCA(vst[sig_genes, ], intgroup = "Response") +
    ggtitle(title)
  
  tiff(filename = PCAsig, units = "in", width = 5, height = 5, res = 300)
  print(p_sig)
  invisible(dev.off())

}

#------------------------------------

#Volcano Plot

sig <- which(res$padj < 0.05)

# If there is significant genes

if (length(sig) > 0) {
  
  p_cutoff <- max(res$pvalue[sig]) *1.000001 
  top <- res$symbol[order(res$padj)][1:15]

} else { 
  
  
  p_cutoff <- 0.05
  top <- res$symbol[order(res$pvalue)][1:15]
  
}

tiff(filename = volcanoF, units = "in", width = 10, height = 10, res = 300)
print(EnhancedVolcano(res,
                        lab = res$symbol,   
                        selectLab = top,  
                        x = "log2FoldChange",
                        y = "pvalue",
                        xlab = bquote(~Log[2]~ "fold change"),
                        pCutoff = p_cutoff,
                        FCcutoff = 0.5,
                        pointSize = 3.0,
                        labSize = 4.0,
                        labCol = "black",
                        labFace = "bold",
                        drawConnectors = TRUE,
                        max.overlaps = Inf))
invisible(dev.off())
  

#Heat map

#Top 25 genes most significant

top_genes <- rownames(res[order(res$padj),])[1:25]
mat25 <- assay(vst)[top_genes,]
rownames(mat25) <- res[top_genes, "symbol"]


anotation_col <- as.data.frame(colData(dds)[, "Response", drop = FALSE])
ord <- order(anotation_col$Response)
mat25 <- mat25[,ord]
anotation_col <- anotation_col[ord, , drop = FALSE]

my_palette <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)

pheatmap(mat25,
         scale = "row",
         color = my_palette,
         annotation_col = anotation_col,
         show_rownames = TRUE,
         show_colnames = FALSE,
         cluster_cols = FALSE,
         fontsize_row = 7,
         main = "Top 25 genes expressed differentially",
         filename = heatmapF,
         width = 20,
         height = 10)


