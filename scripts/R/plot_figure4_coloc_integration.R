source("/home/asset/CLBP_brain_eQTL/03_scripts_R/plot_helpers_lbp.R")
library(tidyr)
library(forcats)
library(data.table)
library(dplyr)
library(ggplot2)

fig_dir <- "/home/asset/CLBP_brain_eQTL/04_results/06_figures"
tab_dir <- "/home/asset/CLBP_brain_eQTL/04_results/05_integrated_tables"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

mr_file    <- "/home/asset/CLBP_brain_eQTL/04_results/04_mr/03_mr_results/MR_results_all.tsv"
coloc_file <- "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/coloc_results_nonMHC.tsv"
magma_file <- "/home/asset/CLBP_brain_eQTL/04_results/02_magma/M13_LOWBACKPAIN_ENSG.genes.out"
pops_file  <- "/home/asset/CLBP_brain_eQTL/04_results/03_pops/M13_LOWBACKPAIN_ENSG.preds"
map_file   <- "/home/asset/CLBP_brain_eQTL/03_scripts_R/ensg_to_symbol_mapping.txt"

stopifnot(file.exists(mr_file))
stopifnot(file.exists(coloc_file))
stopifnot(file.exists(magma_file))
stopifnot(file.exists(pops_file))
stopifnot(file.exists(map_file))

map_dt <- read_symbol_map(map_file)

mr <- fread(mr_file) %>%
  mutate(
    gene_symbol = sub("^.*::", "", exposure),
    is_mhc = is_mhc_gene(gene_symbol)
  ) %>%
  filter(pval_fdr_global < 0.05, !is_mhc)

coloc <- fread(coloc_file) %>%
  mutate(gene_symbol = gene)

magma <- fread(magma_file) %>%
  rename(ENSGID = GENE, MAGMA_P = P, MAGMA_Z = ZSTAT) %>%
  mutate(ENSGID = sub("\\..*$", "", ENSGID)) %>%
  left_join(map_dt, by = "ENSGID") %>%
  filter(!is.na(gene_symbol), gene_symbol != "", !is.na(MAGMA_P))

magma_gene <- magma %>%
  group_by(gene_symbol) %>%
  summarise(
    ENSGID = ENSGID[which.min(MAGMA_P)][1],
    MAGMA_P = min(MAGMA_P, na.rm = TRUE),
    MAGMA_Z = MAGMA_Z[which.min(MAGMA_P)][1],
    .groups = "drop"
  )

pops <- fread(pops_file) %>%
  mutate(ENSGID = sub("\\..*$", "", ENSGID)) %>%
  left_join(map_dt, by = "ENSGID") %>%
  filter(!is.na(gene_symbol), gene_symbol != "", !is.na(PoPS_Score))

pops_gene <- pops %>%
  group_by(gene_symbol) %>%
  summarise(
    ENSGID = ENSGID[which.max(PoPS_Score)][1],
    PoPS_Score = max(PoPS_Score, na.rm = TRUE),
    .groups = "drop"
  )

mr_sig <- mr %>%
  select(cell_type, exposure, gene_symbol, method, nsnp, b, se, pval, pval_fdr_global)

integrated <- mr_sig %>%
  left_join(coloc %>% select(cell_type, gene_symbol, nsnps, PP.H3, PP.H4), by = c("cell_type", "gene_symbol")) %>%
  left_join(magma_gene %>% select(gene_symbol, ENSGID, MAGMA_P, MAGMA_Z), by = "gene_symbol") %>%
  left_join(pops_gene %>% select(gene_symbol, PoPS_Score), by = "gene_symbol") %>%
  mutate(
    priority_group = case_when(
      !is.na(PP.H4) & PP.H4 >= 0.70 ~ "Core",
      !is.na(PP.H4) & PP.H4 >= 0.50 ~ "Supportive",
      TRUE ~ "Lower-priority"
    )
  ) %>%
  arrange(desc(PP.H4), pval_fdr_global)

fwrite(integrated, file.path(tab_dir, "LBP_integrated_candidate_table.tsv"), sep = "\t")

# ---------- Figure 4A ----------
coloc_plot_df <- integrated %>%
  filter(!is.na(PP.H4)) %>%
  mutate(label = paste0(cell_type, "::", gene_symbol)) %>%
  arrange(desc(PP.H4)) %>%
  mutate(label = factor(label, levels = rev(label)))

p4a <- ggplot(coloc_plot_df, aes(x = PP.H4, y = label, color = priority_group)) +
  geom_vline(xintercept = 0.5, linetype = 2, color = "grey60") +
  geom_vline(xintercept = 0.8, linetype = 2, color = "grey60") +
  geom_point(size = 3.2) +
  scale_color_manual(values = priority_pal) +
  labs(x = "PP.H4", y = NULL, color = NULL, title = NULL) +
  theme_lbp()

ggsave(file.path(fig_dir, "Figure4A_coloc_PP4_dotplot_refined.png"), p4a, width = 7.0, height = 5.7, dpi = 300)

# ---------- Figure 4B ----------
heat_df <- integrated %>%
  filter(!is.na(PP.H4)) %>%
  mutate(
    label = paste0(cell_type, "::", gene_symbol),
    coloc_support = PP.H4,
    MR_support = -log10(pval),
    MAGMA_support = -log10(MAGMA_P),
    PoPS_support = PoPS_Score
  ) %>%
  select(label, coloc_support, MR_support, MAGMA_support, PoPS_support) %>%
  mutate(
    coloc_support = scale01(coloc_support),
    MR_support = scale01(MR_support),
    MAGMA_support = scale01(MAGMA_support),
    PoPS_support = scale01(PoPS_support)
  ) %>%
  pivot_longer(-label, names_to = "evidence_type", values_to = "score01") %>%
  mutate(
    evidence_type = factor(
      evidence_type,
      levels = c("coloc_support", "MR_support", "MAGMA_support", "PoPS_support")
    )
  )

heat_order <- integrated %>%
  filter(!is.na(PP.H4)) %>%
  arrange(desc(PP.H4), pval_fdr_global) %>%
  mutate(label = paste0(cell_type, "::", gene_symbol)) %>%
  pull(label)

heat_df$label <- factor(heat_df$label, levels = rev(heat_order))

p4b <- ggplot(heat_df, aes(x = evidence_type, y = label, fill = score01)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(colors = heat_cols, limits = c(0, 1), na.value = "#D9D9D9") +
  labs(x = NULL, y = NULL, fill = "Scaled score", title = NULL) +
  theme_lbp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(fig_dir, "Figure4B_integrated_heatmap_refined.png"), p4b, width = 7.2, height = 5.7, dpi = 300)