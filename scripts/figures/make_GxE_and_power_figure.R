# make_GxE_and_power_figure.R
#
# Figure 1: GxE-ASE genes and the subsampling power analysis.
#
# Reads:
#   results/n_siginificant_subsampling.txt   (from 2_subsample_test_GxE.R)
#   data/DEG_GxE_results.txt                 (from 1_deseq_analysis.R)
#   data/hyarq_counts_for_DESeq2.txt
#   data/meta_for_DESeq2.txt
#
# Writes:
#   figures/1_GxE_genes_and_subsample.png
#   figures/1_GxE_genes_and_subsample.pdf
#
# Run from the repository root.

library(tidyverse)
library(patchwork)

subsetting_results = read_tsv("results/n_siginificant_subsampling.txt")
deseq_results = read_tsv("data/DEG_GxE_results.txt")

# GxE genes figures
scatter_fig = deseq_results %>%
  mutate(padj = ifelse(is.na(padj), 1, padj)) %>%
  arrange(-padj) %>%
  mutate(padj = ifelse(padj > .1, NA, padj),
         alpha = ifelse(is.na(padj), .2, 1)) %>%
ggplot(aes(MO_Log2FC, NC_Log2FC, color=-log10(padj), alpha=alpha)) +
  geom_vline(xintercept=0, lty=2) +
  geom_hline(yintercept=0, lty=2) +
  geom_point(size=.75) +
  theme_classic() +
  labs(x=expression(paste(Log[2](Mo17/B73), " in MO")),
       y=expression(paste(Log[2](Mo17/B73), " in NC")),
       color=expression(-log[10](p[adj]))) +
  lims(x=c(-11,11),
       y=c(-11,11)) +
  scale_color_viridis_c(option="plasma", end=0.9) +
  coord_fixed() +
  guides(alpha = "none", color="none")

deseq_results %>%
  filter(padj < 0.1) %>%
  mutate(single_env = case_when(MO_padj < 0.1 & NC_padj > 0.1 ~ TRUE,
                                MO_padj > 0.1 & NC_padj < 0.1 ~ TRUE,
                                TRUE ~ FALSE)) %>%
  dplyr::select(GeneID, single_env, padj, MO_Log2FC, NC_Log2FC) %>%
  pivot_longer(4:5, names_to = "Loc", values_to = "Log2FC") %>%
  arrange(-padj) %>%
  ggplot(aes(Loc, Log2FC, group=GeneID, color=-log10(padj))) +
  # ggplot(aes(Log2FC)) +
  # geom_histogram()
  geom_line(alpha=1) +
  geom_jitter(height = 0, width=0.05) +
  scale_color_viridis_c(option="plasma", end=0.9)

sig_genes <- deseq_results %>%
  filter(padj < 0.1) %>%
  mutate(delta = NC_Log2FC - MO_Log2FC,
         avg_log2fc = (MO_Log2FC + NC_Log2FC) / 2,
         sign_change = sign(MO_Log2FC) != sign(NC_Log2FC),
         single_env = case_when(MO_padj < 0.1 & NC_padj > 0.1 ~ TRUE,
                                MO_padj > 0.1 & NC_padj < 0.1 ~ TRUE,
                                TRUE ~ FALSE))

signchange_fig = sig_genes %>%
  mutate(category = ifelse(sign_change, "Sign change", "Magnitude change")) %>%
  dplyr::select(GeneID, category, padj, MO_Log2FC, NC_Log2FC) %>%
  pivot_longer(c(MO_Log2FC, NC_Log2FC),
               names_to = "Loc", values_to = "Log2FC") %>%
  mutate(Loc = ifelse(Loc == "MO_Log2FC", "MO", "NC")) %>%
  ggplot(aes(x = Loc, y = Log2FC, group = GeneID,
             color = -log10(padj))) +
  geom_line(alpha = 0.5) +
  geom_point(size = 1, alpha=0.5) +
  facet_wrap(~category) +
  scale_color_viridis_c(option = "plasma", end = 0.9) +
  theme_classic() +
  labs(x = "Environment",
       y = expression(Log[2](Mo17/B73)),
       color = expression(-log[10](p[adj])))

# Test for difference between categories in abs magnitude of location change:
sig_genes %>%
  mutate(category = ifelse(sign_change, "Sign change", "Magnitude change"))%>%
  count(category)
sig_genes %>%
  mutate(category = ifelse(sign_change, "Sign change", "Magnitude change")) %>%
  dplyr::select(GeneID, category, padj, MO_Log2FC, NC_Log2FC) %>%
  mutate(diff = abs(MO_Log2FC - NC_Log2FC)) %>% wilcox.test(diff ~ category, data=.)

# Subsetting figure
subsetting_results %>%
  mutate(perc_sig = nSig/nTest) %>%
  group_by(N) %>%
  summarise(nMin = min(nSig),
            nMax = max(nSig),
            nSig = median(nSig),
            perc_sig = median(perc_sig))
subset_medians = subsetting_results %>% group_by(N) %>% summarise(nSig = median(nSig))
ymax = 550
n_clipped = subsetting_results %>%
  group_by(N) %>% summarise(k = sum(nSig > ymax)) %>% filter(k > 0)
max_n = max(subsetting_results$nSig)
subset_fig = ggplot(subsetting_results[subsetting_results$nSig < ymax, ], aes(N, nSig, group=N)) +
  geom_jitter(height=0, width=0.1, alpha = 0.15, colour = "grey60") +
  geom_smooth(mapping=aes(group=1), data=subset_medians, method = "lm", se = FALSE, colour = "#3366FF", linewidth = 0.8, alpha = 0.7) + 
  geom_boxplot(outliers = FALSE, fill=NA, median.linewidth = 1.2) +
  geom_text(data = n_clipped, aes(x = N, y = ymax, label = sprintf("\U2191 + %i\n(max %i)", k, max_n)),
            inherit.aes = FALSE, vjust = -0.1, size = 2) +
  coord_cartesian(ylim = c(0, ymax+50), clip = "off") +
  labs(x="Number of samples from each environment",
       y="Significant AxE genes") +
  theme_classic() 

scatter_fig + guide_area() + signchange_fig + plot_spacer() + subset_fig +
  patchwork::plot_layout(guides = "collect",
                         design = "111123333
                                   111123333
                                   111145555
                                   111145555") +
  plot_annotation(tag_levels = "A") &
  theme(legend.title.position = "left", legend.title = element_text(angle=90, hjust=0.5)) &
  guides(color = guide_colorbar(barwidth = unit(0.1, "in"), 
                               barheight = unit(1.5, "in")))
ggsave("figures/1_GxE_genes_and_subsample.png", width=10, height=4.5)
ggsave("figures/1_GxE_genes_and_subsample.pdf", width=10, height=4.5)

# Get number and proportion of significant genes for each 
#  subsampling N
subsetting_results %>%
  group_by(N) %>%
  summarise(medianSig = median(nSig),
            medianPerc = median(nSig/nTest))


### Delete below
cts = read_tsv("data/hyarq_counts_for_DESeq2.txt") %>%
  pivot_longer(-Geneid, names_to = "RowID") %>%
  inner_join(read_tsv("data/meta_for_DESeq2.txt"))
passFilter = cts %>%
  group_by(Allele, Condition, Geneid) %>%
  summarise(Count = sum(value), nNonZero = sum(value > 0)) %>%
  ungroup() %>% group_by(Geneid) %>%
  summarize(Pass = all(Count > 0) & all(nNonZero > 3))

deseq_results %>%
  inner_join(passFilter, by=c("GeneID" = "Geneid")) %>%
  filter(padj < 0.1) %>%
  mutate(single_env = case_when(MO_padj < 0.1 & NC_padj > 0.1 ~ TRUE,
                                MO_padj > 0.1 & NC_padj < 0.1 ~ TRUE,
                                TRUE ~ FALSE)) %>%
  dplyr::select(GeneID, single_env, padj, MO_Log2FC, NC_Log2FC, Pass) %>%
  pivot_longer(4:5, names_to = "Loc", values_to = "Log2FC") %>%
  arrange(-padj) %>%
  # ggplot(aes(Loc, Log2FC, group=GeneID, color=-log10(padj))) +
  ggplot(aes(Loc, Log2FC, group=GeneID, color=Pass)) +
  # ggplot(aes(Log2FC)) +
  # geom_histogram()
  geom_line(alpha=1) +
  geom_jitter(height = 0, width=0.05) +
  facet_wrap(~Pass)
  # scale_color_viridis_c(option="plasma", end=0.9)
