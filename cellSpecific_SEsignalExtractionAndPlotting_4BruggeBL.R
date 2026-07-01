# -----------------------------------------------------------------------------
# Brugge and K5A gene signatures associated with SEs and TEs of all cell types
# -----------------------------------------------------------------------------
library(GenomicRanges)          # genomic interval operations
library(EnsDb.Mmusculus.v79)    # reference gene annotation (mouse)
library(ggplot2)                # plotting
library(ggrepel)                # text label repulsion
library(dplyr)                  # data wrangling
library(tidyverse)              # data wrangling

# ---------------------------------------------------------------
# 1. Define helper to process ROSE enhancer files
# ---------------------------------------------------------------
process_ROSE_file <- function(file, gene_set, label) {
    df <- read.delim(file)
    df <- df %>%
        rename(Signal = 7)  # adjust column 7 if needed
    
    # Compute SE cutoff using the same elbow method
    rank_vec <- df$Signal
    rank_vec[rank_vec < 0] <- 0
    cutoff <- calculate_cutoff(rank_vec, drawPlot = FALSE)$absolute
    df$Type <- ifelse(rank_vec > cutoff, "SE", "TE")  # assign SE vs TE
    
    # Map enhancers to nearest genes
    regions_gr <- GRanges(seqnames = df$CHROM,
                          ranges = IRanges(start = df$START, end = df$STOP))
    genes_gr <- genes(EnsDb.Mmusculus.v79)
    seqlevelsStyle(regions_gr) <- "NCBI"
    seqlevelsStyle(genes_gr) <- "NCBI"
    nearest_genes <- nearest(regions_gr, genes_gr)
    df$Gene <- mcols(genes_gr)$gene_name[nearest_genes]
    
    # Filter by your gene set
    df <- df %>% dplyr::filter(Gene %in% gene_set)
    
    # Add metadata
    df$Label <- label
    df$File <- basename(file)
    
    return(df)
}

# ---------------------------------------------------------------
# 2. Define files and gene sets
# ---------------------------------------------------------------
files <- list.files(path = "/Users/chatter/Documents/projects/rose/mtRemoved/",
                    pattern = "_WT_mtRemoved_0KB_STITCHED_TSS_DISTAL_ENHANCER_REGION_MAP.txt$",
                    full.names = TRUE)
brugge_genes <- read.csv("/Users/chatter/Documents/projects/gene_lists/BLsig.csv")$genes_used[1:257]   # or define directly as vector
k5a_genes <- readLines("/Users/chatter/Documents/projects/gene_lists/BL-specificMarkers_associatedWith_accessibleSE.txt")

# ---------------------------------------------------------------
# 3. Run analysis for all cell types and both gene sets
# ---------------------------------------------------------------
results <- list()
for (f in files) {
    results[[paste0(f, "_Brugge")]] <- process_ROSE_file(f, brugge_genes, "Brugge_BL")
    results[[paste0(f, "_K5A")]] <- process_ROSE_file(f, k5a_genes, "K5A_319")
}

# ---------------------------------------------------------------
# 4. Combine all processed results
# ---------------------------------------------------------------
combined_data <- bind_rows(results, .id = "Source")

# Clean sample name
combined_data <- combined_data %>%
    mutate(Sample = str_extract(File, "^[^_]+"),  # e.g. BMyo, K5A, etc.
           Label = factor(Label, levels = c("Brugge_BL", "K5A_319")),
           Type = factor(Type, levels = c("TE", "SE")))

# ---------------------------------------------------------------
# 5. Comparative stats summary
# ---------------------------------------------------------------
summary_stats <- combined_data %>%
    group_by(Sample, Label, Type) %>%
    summarise(Median = median(Signal),
              Mean = mean(Signal),
              Count = n(),
              .groups = "drop")

print(summary_stats)

# ---------------------------------------------------------------
# 6. Comparative Boxplot: SE vs TE per Cell Type
# ---------------------------------------------------------------
ggplot(combined_data, aes(x = Sample, y = Signal, fill = Type)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.7, position = position_dodge(width = 0.8)) +
    geom_jitter(aes(color = Type), alpha = 0.3, size = 0.8, position = position_dodge(width = 0.8)) +
    facet_wrap(~Label, scales = "free_y") +
    labs(title = "Enhancer Signal Intensities for BL Gene Signatures",
         x = "Cell Type", y = "Enhancer Signal (ROSE)") +
    theme_bw(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ---------------------------------------------------------------
# 7. Comparative Violin Plot: SE vs TE per Cell Type
# ---------------------------------------------------------------
ggplot(combined_data, aes(x = Sample, y = Signal, fill = Type)) +
    geom_violin(trim = FALSE, scale = "width", alpha = 0.8, position = position_dodge(width = 0.8)) +
    geom_boxplot(width = 0.1, outlier.shape = NA, position = position_dodge(width = 0.8)) +
    facet_wrap(~Label, scales = "free_y") +
    labs(title = "Violin Plot: SE vs TE Signal Intensities for BL Gene-Associated Enhancers",
         x = "Cell Type", y = "Enhancer Signal (ROSE)") +
    theme_bw(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))


# ---------------------------------------------------------------
# 8. Only plot Brugge BL on SE+TE and SE/TE and also do stats
# ---------------------------------------------------------------
library(ggpubr)

# Filter for Brugge_BL only
df_brugge <- combined_data %>% dplyr::filter(Label == "Brugge_BL")

# Create a violin plot faceted by Type (TE vs SE), add Wilcoxon test p-values
ggplot(df_brugge, aes(x = Sample, y = Signal, fill = Sample)) +
    geom_violin(trim = FALSE, scale = "width", alpha = 0.8) +
    geom_boxplot(width = 0.1, outlier.shape = NA, position = position_dodge(width = 0.8), fill = "white") +
    facet_wrap(~Type, scales = "free_y") +
    labs(title = "Violin Plot: SE vs TE Signal Intensities for Brugge_BL Enhancers",
         x = "Cell Type", y = "Enhancer Signal (ROSE)") +
    theme_bw(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none") +
    stat_compare_means(
        method = "wilcox.test",
        label = "p.format",
        comparisons = combn(unique(df_brugge$Sample), 2, simplify = FALSE),  # all pairwise comparisons
        hide.ns = TRUE            # hide non-significant comparisons
    )

# Collapse SE and TE for Brugge_BL
df_brugge_all <- combined_data %>%
    dplyr::filter(Label == "Brugge_BL") %>%
    dplyr::select(Sample, Signal)  # ignore Type

# Violin + boxplot with pairwise Wilcoxon tests
ggplot(df_brugge_all, aes(x = Sample, y = Signal, fill = Sample)) +
    geom_violin(trim = FALSE, scale = "width", alpha = 0.8) +
    geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white", position = position_dodge(width = 0.8)) +
    labs(title = "Enhancer Signal Intensities Across All Regulatory Elements for Brugge_BL Genes",
         x = "Cell Type", y = "Enhancer Signal (ROSE)") +
    theme_bw(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none") +
    stat_compare_means(
        method = "wilcox.test",
        label = "p.format",
        comparisons = combn(unique(df_brugge_all$Sample), 2, simplify = FALSE),
        hide.ns = TRUE
    )