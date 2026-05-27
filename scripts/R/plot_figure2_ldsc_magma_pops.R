source("/home/asset/CLBP_brain_eQTL/03_scripts_R/plot_helpers_lbp.R")
library(tidyr)

fig_dir <- "/home/asset/CLBP_brain_eQTL/04_results/06_figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

baseline_log <- "/home/asset/CLBP_brain_eQTL/04_results/01_ldsc/M13_LOWBACKPAIN_baselineLD.log"
hm3_log      <- "/home/asset/CLBP_brain_eQTL/04_results/01_ldsc/M13_LOWBACKPAIN.hm3.log"
magma_file   <- "/home/asset/CLBP_brain_eQTL/04_results/02_magma/M13_LOWBACKPAIN_ENSG.genes.out"
pops_file    <- "/home/asset/CLBP_brain_eQTL/04_results/03_pops/M13_LOWBACKPAIN_ENSG.preds"
map_file     <- "/home/asset/CLBP_brain_eQTL/03_scripts_R/ensg_to_symbol_mapping.txt"

stopifnot(file.exists(baseline_log))
stopifnot(file.exists(hm3_log))
stopifnot(file.exists(magma_file))
stopifnot(file.exists(pops_file))
stopifnot(file.exists(map_file))

map_dt <- read_symbol_map(map_file)

# ---------- Figure 2A ----------
ldsc_df <- parse_ldsc_metrics(baseline_log, hm3_log)

p2a_df <- ldsc_df %>%
  filter(!is.na(value)) %>%
  mutate(
    metric = factor(metric, levels = rev(metric)),
    label = ifelse(
      is.na(se),
      sprintf("%.3f", value),
      sprintf("%.3f (%.3f)", value, se)
    )
  )

p2a <- ggplot(p2a_df, aes(x = metric, y = value)) +
  geom_col(fill = blue_fill, width = 0.72) +
  coord_flip() +
  geom_text(aes(label = label), hjust = -0.08, size = 3.6) +
  labs(x = NULL, y = NULL, title = NULL) +
  theme_lbp() +
  ylim(0, max(p2a_df$value, na.rm = TRUE) * 1.28)

ggsave(file.path(fig_dir, "Figure2A_LDSC_summary_refined.png"), p2a, width = 6.3, height = 4.3, dpi = 300)

# ---------- Figure 2B ----------
magma <- fread(magma_file) %>%
  rename(ENSGID = GENE, MAGMA_P = P, MAGMA_Z = ZSTAT) %>%
  mutate(ENSGID = sub("\\..*$", "", ENSGID)) %>%
  left_join(map_dt, by = "ENSGID") %>%
  mutate(
    gene_symbol = ifelse(is.na(gene_symbol) | gene_symbol == "", ENSGID, gene_symbol),
    logP = -log10(MAGMA_P)
  ) %>%
  filter(!is.na(MAGMA_P), !is.na(gene_symbol), gene_symbol != "")

magma_top <- magma %>%
  arrange(MAGMA_P) %>%
  slice(1:15) %>%
  mutate(gene_symbol = factor(gene_symbol, levels = rev(gene_symbol)))

p2b <- ggplot(magma_top, aes(x = gene_symbol, y = logP)) +
  geom_col(fill = blue_fill, width = 0.75) +
  coord_flip() +
  labs(x = NULL, y = expression(-log[10](P)), title = NULL) +
  theme_lbp()

ggsave(file.path(fig_dir, "Figure2B_MAGMA_top15_refined.png"), p2b, width = 6.5, height = 5.1, dpi = 300)

# ---------- Figure 2C ----------
pops <- fread(pops_file) %>%
  mutate(ENSGID = sub("\\..*$", "", ENSGID)) %>%
  left_join(map_dt, by = "ENSGID") %>%
  mutate(
    gene_symbol = ifelse(is.na(gene_symbol) | gene_symbol == "", ENSGID, gene_symbol)
  ) %>%
  filter(!is.na(PoPS_Score), !is.na(gene_symbol), gene_symbol != "")

pops_top <- pops %>%
  arrange(desc(PoPS_Score)) %>%
  slice(1:15) %>%
  mutate(gene_symbol = factor(gene_symbol, levels = rev(gene_symbol)))

p2c <- ggplot(pops_top, aes(x = gene_symbol, y = PoPS_Score)) +
  geom_col(fill = teal_fill, width = 0.75) +
  coord_flip() +
  labs(x = NULL, y = "PoPS score", title = NULL) +
  theme_lbp()

ggsave(file.path(fig_dir, "Figure2C_PoPS_top15_refined.png"), p2c, width = 6.5, height = 5.1, dpi = 300)

# ---------- Figure 2D ----------
magma_gene <- magma %>%
  group_by(gene_symbol) %>%
  summarise(
    MAGMA_P = min(MAGMA_P, na.rm = TRUE),
    logP = max(logP, na.rm = TRUE),
    .groups = "drop"
  )

pops_gene <- pops %>%
  group_by(gene_symbol) %>%
  summarise(
    PoPS_Score = max(PoPS_Score, na.rm = TRUE),
    .groups = "drop"
  )

integrated <- inner_join(magma_gene, pops_gene, by = "gene_symbol")

highlight_genes <- c("GMPPB", "CLEC18A", "DPYSL5", "QPRT", "PPP6R2", "LGI4", "DGKB")
lab_df <- integrated %>% filter(gene_symbol %in% highlight_genes)

p2d <- ggplot(integrated, aes(x = logP, y = PoPS_Score)) +
  geom_point(color = blue_fill, alpha = 0.30, size = 1.8) +
  geom_point(data = lab_df, color = orange_fill, size = 2.6) +
  geom_text(
    data = lab_df,
    aes(label = gene_symbol),
    nudge_y = 0.08,
    size = 3.2,
    check_overlap = TRUE
  ) +
  labs(x = expression(-log[10]("MAGMA P")), y = "PoPS score", title = NULL) +
  theme_lbp()

ggsave(file.path(fig_dir, "Figure2D_MAGMA_PoPS_scatter_refined.png"), p2d, width = 6.0, height = 4.9, dpi = 300)