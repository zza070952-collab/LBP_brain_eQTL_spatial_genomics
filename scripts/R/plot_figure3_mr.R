source("/home/asset/CLBP_brain_eQTL/03_scripts_R/plot_helpers_lbp.R")
library(forcats)

fig_dir <- "/home/asset/CLBP_brain_eQTL/04_results/06_figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

mr_file <- "/home/asset/CLBP_brain_eQTL/04_results/04_mr/03_mr_results/MR_results_all.tsv"
stopifnot(file.exists(mr_file))

mr <- fread(mr_file) %>%
  mutate(
    gene_symbol = sub("^.*::", "", exposure),
    cell_type = as.character(cell_type),
    is_mhc = is_mhc_gene(gene_symbol)
  )

cell_order <- mr %>%
  distinct(cell_type, exposure) %>%
  count(cell_type, name = "n_tested") %>%
  arrange(desc(n_tested)) %>%
  pull(cell_type)

# ---------- Figure 3A ----------
count_all <- mr %>%
  distinct(cell_type, exposure) %>%
  count(cell_type, name = "n_tested") %>%
  mutate(cell_type = factor(cell_type, levels = rev(cell_order)))

p3a <- ggplot(count_all, aes(x = cell_type, y = n_tested, fill = cell_type)) +
  geom_col(width = 0.75, alpha = 0.95) +
  coord_flip() +
  scale_fill_manual(values = cell_pal, guide = "none") +
  labs(x = NULL, y = "Tested exposures", title = NULL) +
  theme_lbp()

ggsave(file.path(fig_dir, "Figure3A_MR_tested_counts_refined.png"), p3a, width = 6.5, height = 4.8, dpi = 300)

# ---------- Figure 3B ----------
count_sig <- mr %>%
  filter(pval_fdr_global < 0.05) %>%
  distinct(cell_type, exposure) %>%
  count(cell_type, name = "n_sig") %>%
  right_join(data.frame(cell_type = unique(mr$cell_type)), by = "cell_type") %>%
  mutate(n_sig = ifelse(is.na(n_sig), 0, n_sig),
         cell_type = factor(cell_type, levels = rev(cell_order)))

p3b <- ggplot(count_sig, aes(x = cell_type, y = n_sig, fill = cell_type)) +
  geom_col(width = 0.75, alpha = 0.95) +
  coord_flip() +
  scale_fill_manual(values = cell_pal, guide = "none") +
  labs(x = NULL, y = "FDR-significant hits", title = NULL) +
  theme_lbp()

ggsave(file.path(fig_dir, "Figure3B_MR_sig_counts_refined.png"), p3b, width = 6.5, height = 4.8, dpi = 300)

# ---------- Figure 3C ----------
top_hits <- mr %>%
  filter(pval_fdr_global < 0.05, !is_mhc) %>%
  arrange(pval_fdr_global, pval) %>%
  slice(1:15) %>%
  mutate(
    lower = b - 1.96 * se,
    upper = b + 1.96 * se,
    label = paste0(cell_type, "::", gene_symbol),
    label = factor(label, levels = rev(label))
  )

p3c <- ggplot(top_hits, aes(x = b, y = label, color = cell_type)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.15, linewidth = 0.7) +
  geom_point(size = 3.0) +
  scale_color_manual(values = cell_pal) +
  labs(x = "MR effect estimate (95% CI)", y = NULL, color = "Cell type", title = NULL) +
  theme_lbp()

ggsave(file.path(fig_dir, "Figure3C_MR_top_hits_refined.png"), p3c, width = 7.2, height = 5.9, dpi = 300)

# ---------- Figure 3D ----------
repeat_genes <- mr %>%
  filter(pval_fdr_global < 0.05, !is_mhc) %>%
  distinct(cell_type, gene_symbol, pval) %>%
  add_count(gene_symbol, name = "n_cells") %>%
  filter(n_cells >= 2) %>%
  mutate(
    value = -log10(pval),
    cell_type = factor(cell_type, levels = cell_order)
  )

p3d <- ggplot(repeat_genes, aes(x = cell_type, y = gene_symbol, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(colors = heat_cols) +
  labs(x = NULL, y = NULL, fill = expression(-log[10](P)), title = NULL) +
  theme_lbp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(fig_dir, "Figure3D_MR_repeat_gene_heatmap_refined.png"), p3d, width = 6.5, height = 4.8, dpi = 300)