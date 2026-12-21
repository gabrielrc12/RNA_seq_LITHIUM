# Load packages

library(clusterProfiler, quietly = TRUE)
library(ggplot2, quietly = TRUE)
library(rstudioapi, quietly = TRUE)
library(msigdbr, quietly = TRUE)
library(dplyr, quietly = TRUE)
library(ggrepel, quietly = TRUE)
library(GOplot, quietly = TRUE)

# Sets of data to work with

allData <- FALSE
BDI <- TRUE
BDII <- FALSE

set.seed(555)


# Inputs

if (allData) {

  data <- "./Results_DGE/allData/Genes_allData.tsv"
  type <- "allData"

} else if (BDI) {
  
  data <- "./Results_DGE/BD_I/Genes_BDI.tsv"
  type <- "BDI"
  
    
} else if (BDII) {
  
  data <- "./Results_DGE/BD_II/Genes_BDII.tsv"
  type <- "BDII"
  
  }


msigdbr_collections()

category <- "C5"

# Outputs GSEA

 resDir <- if (allData) {
  
  "Results_GSEA/allData/"
   
} else if (BDI) {
  
  "Results_GSEA/BD_I/"

} else if (BDII) {
  
  "Results_GSEA/BD_II/"
}
 
dir.create(resDir, recursive = TRUE, showWarnings = FALSE)
 
GSEAF <- paste0 (resDir, "gsea_results_", type, ".tsv")
GSEApl <- paste0 (resDir, "gsea_bubbleplot_", type, ".png")


# Outputs ORA

resDir <- if (allData) {
  
  "Results_ORA/allData/"
  
} else if (BDI) {
  
  "Results_ORA/BD_I/"
  
} else if (BDII) {
  
  "Results_ORA/BD_II/"
}


dir.create(resDir, recursive = TRUE, showWarnings = FALSE)
  
ORAF <- paste0 (resDir, "ora_results_", type, ".tsv")
ORApl <- paste0 (resDir, "ora_bubbleplot_", type, ".png")

  

#GSEA

 # Prepare de ranked list sorted by wald statistic

genes <- read.table( data, header = TRUE, sep = "\t", stringsAsFactors = FALSE )

stats <- setNames(genes$stat, genes$X)

stats <- sort(stats, decreasing = TRUE)

# Download the geneset from the database

term2gene <- msigdbr(
  species = "Homo sapiens",
  category = category
) %>%
  filter(ensembl_gene %in% genes$X) %>%
  select(gs_name, ensembl_gene)


gsea <- GSEA(
  geneList      = stats,
  TERM2GENE     = term2gene,
  minGSSize     = 10,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  eps           = 0,      
  seed          = TRUE,
  verbose       = FALSE
)


# Save GSEA results

gseares <- gsea@result

write.table(gseares, file = GSEAF, sep = "\t",
            row.names = FALSE)

# ORA

sig <-rownames (genes [genes$padj < 0.05,])

if (length(sig) > 10) { # We assume at least 10 sig genes to do ORA wit adj-pvalue

  sig_genes <- genes[genes$padj < 0.05, ]


 } else {
   
  sig_genes <- genes[genes$pvalue < 0.05, ] # We do it with nominal p-value
   
 }

sig_genes <- sig_genes$X

universe <- genes$X

ora <- enricher(
  gene          = sig_genes,
  universe      = universe,
  TERM2GENE     = term2gene,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  minGSSize     = 10,
  maxGSSize     = 500
)

# Save ORA results

ora_res <- ora@result

write.table(ora_res, file = ORAF, sep = "\t",
            row.names = FALSE)


#--------------------------------------


#  Funtion to extract ontology category from term descriptions

extract_ontology_category <- function(descriptions) {
  ifelse(
    grepl("^GOBP_", descriptions), "BP",
    ifelse(
      grepl("^GOCC_", descriptions), "CC",
      ifelse(
        grepl("^GOMF_", descriptions), "MF",
        ifelse(grepl("^HP_", descriptions), "HP", NA_character_)
      )
    )
  )
}

# Format enrichment results for GOplot, filter valid entries, and keep top N terms

prepare_goplot_terms <- function(res_df, genes_col, n_top = 15) {
  
  terms_df <- data.frame(
    category = extract_ontology_category(res_df$Description),
    ID = res_df$ID,
    term = res_df$Description,
    adj_pval = res_df$p.adjust,
    genes = gsub("/", ", ", res_df[[genes_col]]),
    stringsAsFactors = FALSE
  )
  
  terms_df <- terms_df[!is.na(terms_df$category) & !is.na(terms_df$adj_pval), ]
  terms_df <- terms_df[order(terms_df$adj_pval, decreasing = FALSE), ]
  head(terms_df, n_top)
}

# Generate bubble plot

make_bubble_plot <- function(circ_obj, plot_title, n_labels = 15) {
  
  # Filter missing categories and compute -log10(adjusted p-value)
  
  df_plot <- subset(circ_obj, !is.na(category) & category != "NA")
  df_plot$neg_log10_padj <- -log10(df_plot$adj_pval)
  max_z <- ceiling(max(abs(df_plot$zscore), na.rm = TRUE))
  
  # Labels for the four categories
  
  cat_labels <- c(
    BP = "Biological Process (BP)",
    CC = "Cellular Component (CC)",
    MF = "Molecular Function (MF)",
    HP = "Human Phenotype (HP)"
  )
  
  # Keep one row per term to avoid duplicate labels
  
  df_labels <- df_plot[!duplicated(df_plot$term), ]
  df_labels <- df_labels[order(-df_labels$neg_log10_padj), ]
  df_labels <- head(df_labels, n_labels)
  
  # Strip ontology prefixes and replace underscores with spaces
  
  df_labels$label <- gsub("^(GOBP_|GOCC_|GOMF_|HP_)", "", df_labels$term)
  df_labels$label <- tolower(gsub("_", " ", df_labels$label))
  
  # Bubble plot
  
  ggplot(df_plot, aes(x = zscore, y = neg_log10_padj, fill = category, size = count)) +
    geom_point(shape = 21, colour = "black", alpha = 0.65) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "orange") +
    geom_text_repel(
      data = df_labels,
      aes(label = label),
      size = 3.0,
      lineheight = 0.9,
      force = 8,
      force_pull = 0.5,
      nudge_y = 0.15,
      box.padding = 0.7,
      point.padding = 0.4,
      min.segment.length = 0.1,
      max.overlaps = Inf,
      xlim = c(-max_z - 0.5, max_z + 0.5),
      ylim = c(0.05, NA),
      segment.colour = "grey40"
    ) +
    
    scale_fill_manual(
      name = "Category",
      labels = cat_labels,
      values = c(BP = "#E41A1C", CC = "#377EB8", MF = "#4DAF4A", HP = "#984EA3")
    ) +
    scale_size_continuous(name = "Gene count", range = c(2, 12)) +
    coord_cartesian(
      xlim = c(-max_z - 0.5, max_z + 0.5),
      ylim = c(-0.15, NA)
    )  +
    labs(
      title = plot_title,
      x = "z-score",
      y = expression(-log[10](adjusted~p-value))
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      legend.key.size = unit(1.1, "lines"),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background = element_rect(fill = "white", colour = NA)
    ) +
    guides(
      fill = guide_legend(override.aes = list(size = 5)),
      size = guide_legend(override.aes = list(fill = "grey70", colour = "black"))
    )
}

# Build GOplot object, render bubble plot, and save to disk

run_enrichment_bubble <- function(terms_df,
                                  gen_df, 
                                  plot_title, 
                                  out_file,
                                  n_labels = 15, 
                                  width = 10, 
                                  height = 7) {
  
  circ_obj <- circle_dat(terms = terms_df, genes = gen_df)
  plt <- make_bubble_plot(circ_obj, plot_title = plot_title, n_labels = n_labels)
  
  ggsave(
    filename = out_file,
    plot = plt,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
  
  invisible(plt)
}

# Prepare DESeq2 table for GOplot

gen_df <- data.frame(
  ID = genes$X,
  logFC = genes$log2FoldChange,
  stringsAsFactors = FALSE
)

# Number of top terms ranked by adjusted p-value

n_top <- 15

# GSEA

terms_gsea_top <- prepare_goplot_terms(gseares, genes_col = "core_enrichment", 
                                       n_top = n_top)
p_gsea <- run_enrichment_bubble(
  terms_df = terms_gsea_top,
  gen_df = gen_df,
  plot_title = "GSEA Functional Enrichment Bubble Plot",
  out_file = GSEApl,
  n_labels = n_top
)

# ORA 

terms_ora_top <- prepare_goplot_terms(ora_res, genes_col = "geneID",
                                      n_top = n_top)
p_ora <- run_enrichment_bubble(
  terms_df = terms_ora_top,
  gen_df = gen_df,
  plot_title = "ORA Functional Enrichment Bubble Plot",
  out_file = ORApl,
  n_labels = n_top
)

