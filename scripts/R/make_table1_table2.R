source("/home/asset/CLBP_brain_eQTL/03_scripts_R/plot_helpers_lbp.R")
library(data.table)
library(dplyr)

out_dir <- "/home/asset/CLBP_brain_eQTL/04_results/07_tables"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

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

# ---------------- Table 1: MR results ----------------
mr <- fread(mr_file) %>%
  mutate(
    gene_symbol = sub("^.*::", "", exposure),
    is_mhc = is_mhc_gene(gene_symbol)
  )

table1 <- mr %>%
  filter(pval_fdr_global < 0.05) %>%
  mutate(
    beta = b,
    SE = se,
    P = pval,
    FDR = pval_fdr_global,
    direction = ifelse(beta > 0, "Positive", "Negative"),
    MHC_flag = ifelse(is_mhc, "Yes", "No")
  ) %>%
  select(
    cell_type,
    gene_symbol,
    exposure,
    method,
    nsnp,
    beta,
    SE,
    P,
    FDR,
    direction,
    MHC_flag
  ) %>%
  arrange(FDR, P)

fwrite(table1, file.path(out_dir, "Table1_MR_significant_hits.tsv"), sep = "\t")
write.csv(table1, file.path(out_dir, "Table1_MR_significant_hits.csv"), row.names = FALSE)

# ---------------- prep MAGMA / PoPS ----------------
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

coloc <- fread(coloc_file) %>%
  mutate(gene_symbol = gene)

# ---------------- Table 2: integrated evidence ----------------
table2 <- mr %>%
  mutate(
    gene_symbol = sub("^.*::", "", exposure),
    is_mhc = is_mhc_gene(gene_symbol)
  ) %>%
  filter(pval_fdr_global < 0.05, !is_mhc) %>%
  left_join(coloc %>% select(cell_type, gene_symbol, nsnps, PP.H3, PP.H4), by = c("cell_type", "gene_symbol")) %>%
  left_join(magma_gene %>% select(gene_symbol, ENSGID, MAGMA_P, MAGMA_Z), by = "gene_symbol") %>%
  left_join(pops_gene %>% select(gene_symbol, PoPS_Score), by = "gene_symbol") %>%
  mutate(
    beta = b,
    SE = se,
    P = pval,
    FDR = pval_fdr_global,
    priority_group = case_when(
      !is.na(PP.H4) & PP.H4 >= 0.70 ~ "Core",
      !is.na(PP.H4) & PP.H4 >= 0.50 ~ "Supportive",
      TRUE ~ "Lower-priority"
    )
  ) %>%
  select(
    cell_type,
    gene_symbol,
    ENSGID,
    method,
    nsnp,
    beta,
    SE,
    P,
    FDR,
    PP.H3,
    PP.H4,
    MAGMA_P,
    MAGMA_Z,
    PoPS_Score,
    priority_group
  ) %>%
  arrange(desc(PP.H4), FDR, P)

fwrite(table2, file.path(out_dir, "Table2_Integrated_evidence_nonMHC.tsv"), sep = "\t")
write.csv(table2, file.path(out_dir, "Table2_Integrated_evidence_nonMHC.csv"), row.names = FALSE)