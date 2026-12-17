################################################################################
# 1_deseq_analysis.R
#
# Allele-specific expression (ASE) and allele-by-environment (GxE) analysis of
# B73 x Mo17 hybrids grown in two environments (MO, NC) using DESeq2.
#
# Steps:
#   1. Load allele-specific counts (Ref = B73, Alt = Mo17) and sample metadata.
#   2. Filter genes: in every Environment x Allele group, >0 total reads and
#      >3 samples with nonzero counts.
#   3. Fit ~ Environment + Environment:sampleID + Environment:Allele with size
#      factors fixed at 1, and extract:
#        - the allelic ratio (log2 Alt/Ref) within each environment
#        - the GxE contrast (difference in allelic ratio between environments)
#      results() is called with independentFiltering = FALSE, so BH adjustment
#      is applied across all tested genes.
#   4. Define gene sets:
#        - GxE genes:  GxE padj < padj_thresh (0.1)
#        - background: tested genes that are not GxE genes
#        - G genes:    padj < 0.1 in both environments, same direction
#   5. Fit an Environment-only model on the same counts (total expression
#      differences between environments).
#
# Reads:
#   data/meta_for_DESeq2.txt
#   data/hyarq_counts_for_DESeq2.txt
#
# Writes:
#   data/DESeq2_results.rdata                  (mo_ratio, nc_ratio, ge, dds2, meta, counts)
#   data/DEG_GxE_results.txt                   (per-environment LFC/padj + GxE pvalue/padj)
#   data/GxE_allele_specific_test_results.txt  (full DESeq2 output for the GxE contrast)
#   data/GxE_gene_IDs.txt
#   data/background_gene_IDs.txt
#   data/DEG_Env_results.txt                   (Environment-only model results)
#   data/G_gene_IDs.txt
################################################################################

library(tidyverse)
library(magrittr)
library(DESeq2)

padj_thresh <- 0.1   # FDR threshold for GxE gene set definition

# Directory layout (relative to project root gxe_ase/)
DATA_DIR    <- "data"
RESULTS_DIR <- "results"
FIGURES_DIR <- "figures"

# ------------------------------------------------------------------------------
# DATA LOADING
# ------------------------------------------------------------------------------

meta <- read_tsv(file.path(DATA_DIR, "meta_for_DESeq2.txt")) %>%
  rename("Condition" = "Environment")
counts_raw <- read_tsv(file.path(DATA_DIR, "hyarq_counts_for_DESeq2.txt"))
geneids <- counts_raw$Geneid[, drop = TRUE]
counts <- as.matrix(counts_raw[, -1])
rownames(counts) <- geneids

# Add within-environment sample ID (runs 1:n_samples within each env)
sampleID <- meta %>%
  distinct(Environment, LibraryID) %>%
  group_by(Environment) %>%
  mutate(sampleID = 1:n())

meta <- left_join(meta, sampleID) %>%
  mutate(
    sampleID    = factor(sampleID),
    Allele      = factor(Allele, levels = c("Ref", "Alt")),
    Environment = factor(Environment, levels = c("NC", "MO"))
  )

# Long-format counts for downstream pre-filter
counts_long <- counts %>%
  as_tibble(rownames = "GeneID") %>%
  pivot_longer(-GeneID, names_to = "RowID", values_to = "Count")

# Filter genes: keep those that, in every Environment x Allele group, have >0
#  total reads and >3 samples (i.e., at least 4 of 14) with nonzero counts.

valid_genes = counts_long %>%
  inner_join(meta[,c("RowID", "Allele", "Environment")]) %>%
  group_by(GeneID, Allele, Environment) %>%
  summarise(sumCount = sum(Count),
            nNonZero = sum(Count > 0)) %>%
  ungroup() %>% group_by(GeneID) %>%
  filter(all(sumCount > 0), all(nNonZero > 3)) %>%
  distinct(GeneID) %>% ungroup()
counts = counts[rownames(counts) %in% valid_genes$GeneID, ]

# ------------------------------------------------------------------------------
# DESEQ2 MODEL
#
# Design follows the allele-specific expression approach described at:
# https://rpubs.com/mikelove/ase
#
# The model tests for changes in the Alt/Ref (Mo17/B73) ratio between
# environments (MO vs NC). Key design terms:
#   ~ Environment + Environment:sampleID + Environment:Allele
#
# Environment:sampleID accounts for sample-to-sample variation in total
# expression within each environment (acts as a sample normalization per env).
# Environment:Allele estimates the allelic ratio within each environment.
#
# Size factors are set to 1 because we only compare alleles within the same
# sample — inter-sample normalization is not appropriate here.
# ------------------------------------------------------------------------------

dds2 <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = meta,
  design    = ~ Environment + Environment:sampleID + Environment:Allele
)
sizeFactors(dds2) <- rep(1, nrow(meta))
dds2 <- DESeq(dds2)

# Environment-specific allelic ratios (log2 Alt/Ref in each environment)
mo_ratio <- results(dds2, name = "EnvironmentMO.AlleleAlt", independentFiltering = FALSE)
nc_ratio <- results(dds2, name = "EnvironmentNC.AlleleAlt", independentFiltering = FALSE)

# GxE interaction: tests whether the Alt/Ref ratio DIFFERS between environments
ge <- results(dds2, contrast = list("EnvironmentMO.AlleleAlt",
                                     "EnvironmentNC.AlleleAlt"),
              independentFiltering = FALSE)

# Save DESeq2 objects for downstream analyses (co-expression VST extraction, etc.)
save(mo_ratio, nc_ratio, ge, dds2, meta, counts,
     file = file.path(DATA_DIR, "DESeq2_results.rdata"))
message("DESeq2 results saved to data/DESeq2_results.rdata")

# ------------------------------------------------------------------------------
# BUILD RESULTS TABLE (toPlot)
#
# One row per gene: per-environment allelic log2FC and padj (MO, NC) plus the
# GxE interaction pvalue and padj.
# ------------------------------------------------------------------------------

toPlot <- full_join(
  full_join(
    mo_ratio %>%
      as_tibble(rownames = "GeneID") %>%
      dplyr::select(GeneID, MO_Log2FC = log2FoldChange, MO_padj = padj),
    nc_ratio %>%
      as_tibble(rownames = "GeneID") %>%
      dplyr::select(GeneID, NC_Log2FC = log2FoldChange, NC_padj = padj)
  ),
  ge %>%
    as_tibble(rownames = "GeneID") %>%
    dplyr::select(GeneID, pvalue, padj)
)

# Write full GxE results (MO_Log2FC, MO_padj, NC_Log2FC, NC_padj, pvalue, padj)
# MO_padj / NC_padj are the per-environment allele-ratio FDR values; used to
# define the G (constitutive ASE) gene set below.
write_tsv(toPlot, file.path(DATA_DIR, "DEG_GxE_results.txt"))
message("GxE results written to data/DEG_GxE_results.txt")

# Write full DESeq2 GxE output (baseMean, log2FoldChange, lfcSE, stat, pvalue, padj).
# Complements DEG_GxE_results.txt (which has MO/NC per-environment LFCs) with
# baseMean and the interaction test statistic.
write_tsv(as_tibble(ge, rownames = "GeneID"),
          file.path(DATA_DIR, "GxE_allele_specific_test_results.txt"))
message("Full GxE DESeq2 results written to data/GxE_allele_specific_test_results.txt")

# ------------------------------------------------------------------------------
# GENE SET DEFINITIONS
#
# Universe: genes that pass the expression filter above and have a valid
#   GxE p-value from DESeq2.
# GxE gene set: universe genes with GxE padj < padj_thresh.
# Background gene set: universe genes that are not in the GxE set.
# ------------------------------------------------------------------------------

# Genes that were tested (have a valid pvalue)
tested_genes <- toPlot %>%
  drop_na(pvalue) %>%
  pull(GeneID)

# Alternative count pre-filter (not used): >10 counts in >5 sample×allele columns
# enough_counts <- counts_long %>%
#   group_by(GeneID) %>%
#   summarise(n_above_10 = sum(Count > 10)) %>%
#   filter(n_above_10 > 5) %>%
#   pull(GeneID)

# Universe = tested AND passes count filter
# universe <- intersect(tested_genes, enough_counts)
universe <- tested_genes
# message(sprintf("Pre-filtered universe: %d genes (%d tested, %d pass count filter)",
#                 length(universe), length(tested_genes), length(enough_counts)))
message(sprintf("Filtered universe: %d genes",
                length(universe)))

# GxE genes: padj < threshold within universe
# NA padj → treated as 1.0 (non-significant)
padj_vec <- toPlot$padj
padj_vec[is.na(padj_vec)] <- 1.0
names(padj_vec) <- toPlot$GeneID

sig_ge  <- universe[padj_vec[universe] < padj_thresh]
bg_genes <- setdiff(universe, sig_ge)

message(sprintf("GxE genes (padj < %.2f, pre-filtered): %d",
                padj_thresh, length(sig_ge)))
message(sprintf("Background genes (pre-filtered, not GxE): %d",
                length(bg_genes)))

# Sanity check: all GxE genes should be in universe
stopifnot(all(sig_ge %in% universe))

# Write gene sets
write.table(sig_ge,   file.path(DATA_DIR, "GxE_gene_IDs.txt"),
            row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")
write.table(bg_genes, file.path(DATA_DIR, "background_gene_IDs.txt"),
            row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")
message("Gene sets written.")

# ------------------------------------------------------------------------------
# ENVIRONMENT GENE SET
# ------------------------------------------------------------------------------

# Environment main effect (summed allele expression, ignores ASE)
dds_e <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = meta,
  design    = ~ Environment
)
dds_e  <- DESeq(dds_e)
e_res  <- results(dds_e, independentFiltering = FALSE)
sig_e  <- rownames(e_res)[!is.na(e_res$pvalue) & e_res$pvalue < 0.05]
write_tsv(as_tibble(e_res, rownames = "GeneID"), file.path(DATA_DIR, "DEG_Env_results.txt"))

# ------------------------------------------------------------------------------
# G GENE SET (constitutive allele-specific expression)
#
# G genes have a consistent allelic imbalance in BOTH environments — the
# Mo17/B73 ratio is shifted in the same direction in MO and NC.
#
# Definition:
#   (1) FDR < padj_thresh (0.1) in BOTH the MO-specific and NC-specific allele
#       ratio tests (MO_padj and NC_padj columns in toPlot).
#   (2) Same sign of log2FC in both environments (genes significant in both
#       environments but with opposite allelic ratios are not G genes).
#   (3) Restricted to the same tested universe as the GxE gene set.
#
# NA padj → treated as 1.0, consistent with the GxE definition above.
# ------------------------------------------------------------------------------

mo_padj_vec <- toPlot$MO_padj; mo_padj_vec[is.na(mo_padj_vec)] <- 1.0
nc_padj_vec <- toPlot$NC_padj; nc_padj_vec[is.na(nc_padj_vec)] <- 1.0
mo_lfc_vec  <- toPlot$MO_Log2FC
nc_lfc_vec  <- toPlot$NC_Log2FC
names(mo_padj_vec) <- names(nc_padj_vec) <-
  names(mo_lfc_vec) <- names(nc_lfc_vec) <- toPlot$GeneID

sig_g <- universe[
  mo_padj_vec[universe] < padj_thresh &
  nc_padj_vec[universe] < padj_thresh &
  !is.na(mo_lfc_vec[universe]) &
  !is.na(nc_lfc_vec[universe]) &
  sign(mo_lfc_vec[universe]) == sign(nc_lfc_vec[universe])
]

message(sprintf("G genes (padj < %.2f in both envs, same direction, pre-filtered): %d",
                padj_thresh, length(sig_g)))
message(sprintf("  GxE ∩ G overlap: %d genes (%.1f%% of GxE, %.1f%% of G)",
                length(intersect(sig_ge, sig_g)),
                100 * length(intersect(sig_ge, sig_g)) / max(length(sig_ge), 1),
                100 * length(intersect(sig_ge, sig_g)) / max(length(sig_g),  1)))

write.table(sig_g, file.path(DATA_DIR, "G_gene_IDs.txt"),
            row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")
message("G gene IDs written to data/G_gene_IDs.txt")

# ------------------------------------------------------------------------------
# FIGURE: GxE scatter (MO_Log2FC vs NC_Log2FC)
# ------------------------------------------------------------------------------

# pthresh_plot <- padj_thresh  # colour by padj < 0.1
# 
# p_scatter <- ggplot(mapping = aes(MO_Log2FC, NC_Log2FC)) +
#   geom_point(
#     data = toPlot %>% filter(is.na(padj) | padj >= pthresh_plot),
#     size = 0.5, color = "gray"
#   ) +
#   geom_point(
#     data = toPlot %>%
#       filter(!is.na(padj) & padj < pthresh_plot) %>%
#       arrange(desc(padj)) %>%
#       mutate(neg_log_padj = pmin(-log10(padj), 3)),
#     size = 0.5,
#     mapping = aes(color = neg_log_padj)
#   ) +
#   scale_color_continuous(
#     breaks = seq(1, 3, 0.5),
#     labels = c("1.0", "1.5", "2.0", "2.5", "\u2265 3.0"),
#     name   = expression(-log[10](p[adj]))
#   ) +
#   theme_classic() +
#   labs(
#     x        = expression(paste(Log[2](Alt/Ref), " in MO")),
#     y        = expression(paste(Log[2](Alt/Ref), " in NC")),
#     title    = sprintf("GxE-ASE genes (padj < %.1f, n = %d)",
#                        pthresh_plot, length(sig_ge)),
#     subtitle = sprintf("Background: %d pre-filtered genes", length(bg_genes))
#   ) +
#   coord_cartesian(xlim = c(-2.5, 2.5), ylim = c(-2.5, 2.5))
# 
# ggsave(file.path(FIGURES_DIR, "gxe_scatter_padj01.pdf"), p_scatter,
#        width = 5, height = 4.5)
# message("Scatter plot saved.")
