# ===============================================================
# Load required libraries
# ===============================================================
# ggplot2    : visualization
# ggrepel    : non-overlapping text labels in plots
# Signac     : chromatin accessibility analysis (not directly used here,
#              but relevant for ATAC integration)
# Seurat     : single-cell RNA-seq analysis framework
# dplyr      : data manipulation
# ===============================================================
library(ggplot2)
library(ggrepel)
library(Signac)
library(Seurat)
library(dplyr)


# ===============================================================
# 1. Read annotated Super-Enhancer file
#    (HOMER annotatePeaks.pl output)
# ===============================================================
# This file contains super-enhancer genomic regions annotated
# to nearby genes using HOMER.
# Each row corresponds to a stitched SE region, with gene
# associations inferred by proximity.
# ===============================================================
se_annot <- read.delim(
    "/Users/chatter/Documents/projects/rose/mtRemoved/ML_WT/ML_WT_mtRemoved_Gateway_SuperEnhancers_annotated.txt",
    header = TRUE,
    stringsAsFactors = FALSE
)

# Ensure column names are syntactically valid R identifiers
# (e.g., spaces, special characters converted to '.')
colnames(se_annot) <- make.names(colnames(se_annot))

# Explicit sanity check:
# HOMER annotatePeaks output should contain a Gene.Name column
# If this fails, downstream gene matching would be invalid
stopifnot("Gene.Name" %in% colnames(se_annot))

# Extract the unique set of genes associated with ML super-enhancers
# This defines the gene universe for downstream restriction
se_genes <- unique(se_annot$Gene.Name)


# ===============================================================
# 2. Load Seurat object and perform differential expression
# ===============================================================
# Load integrated scRNA-seq object containing epithelial cells
# from WT and Bptf KO conditions
ctrl <- readRDS(
    "/Users/chatter/Documents/projects/Integrated_K5/allMG_BptfKOvWT_EpcamCells.Rds"
)

# Define identities for DE comparison:
# ident.1 : Mixed-lineage WT cells
# ident.2 : Other epithelial lineages pooled together
ident.1 <- "Mixed-lineage_WT2"
ident.2 <- c("BMyo_WT2", "LASPs_WT2", "LHS_WT2")

# Perform differential expression analysis
# Key choices:
# - min.pct = 0          : include all genes, no expression filtering
# - logfc.threshold = -Inf : no fold-change filtering
# - densify = TRUE       : required for large sparse matrices
#
# This configuration is appropriate for ranking-based analyses
# rather than thresholded DEG calling
markers <- FindMarkers(
    ctrl,
    ident.1 = ident.1,
    ident.2 = ident.2,
    min.pct = 0,
    logfc.threshold = -Inf,
    densify = TRUE
)

# Explicitly store gene names as a column rather than rownames
# This simplifies downstream joins and filtering
markers$Gene.Name <- rownames(markers)

# Sort genes by log2 fold change (Mixed-lineage vs others)
# Negative values = lower expression in Mixed-lineage
markers <- markers %>% arrange(avg_log2FC)


# ===============================================================
# 3. Restrict DE results to SE-associated genes
# ===============================================================
# Subset DE results to only genes linked to ML super-enhancers
# This tests whether ML SE-associated genes show coordinated
# transcriptional bias
df <- markers %>%
    filter(Gene.Name %in% se_genes) %>%
    mutate(
        # Rank genes by fold change
        # ties.method = "first" ensures deterministic ranking
        rank = rank(avg_log2FC, ties.method = "first"),

        # Placeholder flag indicating ATAC association
        # (useful if later merging with chromatin data)
        atac_matched = "true"
    )


# ===============================================================
# 4. Summary statistics
# ===============================================================
# Count directionality of expression changes among SE-linked genes
# Threshold here is simply sign-based (no magnitude cutoff)
upregulated   <- sum(df$avg_log2FC > 0)
downregulated <- sum(df$avg_log2FC < 0)

cat("Upregulated SE-linked genes:", upregulated, "\n")
cat("Downregulated SE-linked genes:", downregulated, "\n")


# ===============================================================
# 5. Rank vs fold-change visualization
# ===============================================================
# Scatter plot showing distribution of SE-linked genes
# ranked by expression bias
#
# This plot emphasizes:
# - Global skew in SE-linked gene expression
# - Individual genes driving the effect
# ===============================================================
ggplot(df, aes(x = rank, y = avg_log2FC)) +
    geom_point(
        color = "firebrick1",
        size = 2
    ) +
    geom_text_repel(
        aes(label = Gene.Name),
        min.segment.length = 0,
        arrow = arrow(length = unit(0.010, "npc")),
        point.padding = 0.15,
        box.padding = 0.5,
        color = "skyblue4",
        size = 3,
        max.overlaps = 20
    ) +
    labs(
        title = "Super-Enhancer–Associated Genes (LHS)",
        x = "Rank",
        y = "Gene expression fold change (log2)"
    ) +
    theme_classic(base_size = 10) +
    theme(
        axis.text  = element_text(size = 10),
        axis.title = element_text(size = 10),
        legend.position = "none"
    )


# ===============================================================
# 6. Extract downregulated SE-associated genes
# ===============================================================
# Identify genes associated with ML super-enhancers that are
# transcriptionally reduced in Mixed-lineage cells
#
# These genes are strong candidates for:
# - Loss of SE-driven transcription
# - BPTF-dependent regulation
downregulated_genes <- df %>%
    filter(avg_log2FC < 0) %>%
    pull(Gene.Name)

# Quick inspection
length(downregulated_genes)
head(downregulated_genes)


# ===============================================================
# 7. Export full DE table
# ===============================================================
# Write the *complete* differential expression table (not restricted
# to SE genes) for archival, supplementary material, or reuse
#
# Note: file extension is .csv but write.table defaults to tab-delimited.
# Consider write.csv() if strict CSV format is desired.
write.table(
    markers,
    "/Users/chatter/Documents/Cell_manuscript Source Files/BL_SEassociated_DEGs.csv"
)
