suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
})

# =========================
# 0. CONFIG
# =========================
project_root <- "/home/asset/CLBP_brain_eQTL"

# input files
baseline_log <- file.path(project_root, "04_results/01_ldsc/M13_LOWBACKPAIN_baselineLD.log")
hm3_log      <- file.path(project_root, "04_results/01_ldsc/M13_LOWBACKPAIN.hm3.log")

magma_file   <- file.path(project_root, "04_results/02_magma/M13_LOWBACKPAIN_ENSG.genes.out")
pops_file    <- file.path(project_root, "04_results/03_pops/M13_LOWBACKPAIN_ENSG.preds")
mr_file      <- file.path(project_root, "04_results/04_mr/03_mr_results/MR_results_all.tsv")
coloc_file   <- file.path(project_root, "04_results/04_mr/04_coloc/coloc_results_nonMHC.tsv")
integrated_file <- file.path(project_root, "04_results/05_integrated_tables/LBP_integrated_candidate_table.tsv")

map_file     <- file.path(project_root, "03_scripts_R/ensg_to_symbol_mapping.txt")

# output
out_dir <- file.path(project_root, "04_results/07_supplementary_tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# =========================
# 1. HELPERS
# =========================
stopifnot(file.exists(baseline_log))
stopifnot(file.exists(hm3_log))
stopifnot(file.exists(magma_file))
stopifnot(file.exists(pops_file))
stopifnot(file.exists(mr_file))
stopifnot(file.exists(coloc_file))
stopifnot(file.exists(map_file))

read_symbol_map <- function(path) {
  dt <- fread(path, sep = "\t", header = FALSE, fill = TRUE, quote = "", data.table = FALSE)
  if (ncol(dt) < 2) stop("Mapping file must have at least 2 columns.")

  ensg <- sub("\\..*$", "", as.character(dt[[1]]))
  raw2 <- as.character(dt[[2]])

  sym <- raw2
  has_gene_name <- grepl('gene_name "', raw2)
  sym[has_gene_name] <- sub('.*gene_name "([^"]+)".*', '\\1', raw2[has_gene_name])
  sym[!has_gene_name] <- sub('^"?([^";]+).*', '\\1', raw2[!has_gene_name])

  sym <- gsub('"', "", sym)
  sym <- trimws(sym)
  sym <- sub(";.*$", "", sym)

  out <- data.frame(
    ENSGID = ensg,
    gene_symbol = sym,
    stringsAsFactors = FALSE
  )

  out %>%
    filter(!is.na(ENSGID), ENSGID != "", !is.na(gene_symbol), gene_symbol != "") %>%
    distinct(ENSGID, .keep_all = TRUE)
}

extract_main_se <- function(lines, pattern) {
  x <- grep(pattern, lines, value = TRUE)
  if (length(x) == 0) return(c(value = NA_real_, se = NA_real_))
  m <- str_match(x[1], "([-0-9.eE]+) \\(([-0-9.eE]+)\\)")
  c(value = as.numeric(m[,2]), se = as.numeric(m[,3]))
}

extract_eq_value <- function(lines, pattern) {
  x <- grep(pattern, lines, value = TRUE)
  if (length(x) == 0) return(NA_real_)
  m <- str_match(x[1], "=\\s*([-0-9.eE]+)")
  if (!is.na(m[,2])) return(as.numeric(m[,2]))
  m2 <- str_match(x[1], "([-0-9.eE]+)\\s*$")
  as.numeric(m2[,2])
}

extract_integer_from_line <- function(lines, pattern) {
  x <- grep(pattern, lines, value = TRUE)
  if (length(x) == 0) return(NA_integer_)
  m <- str_match(x[1], "([0-9,]+)")
  as.integer(gsub(",", "", m[,2]))
}

is_mhc_gene <- function(gene_symbol) {
  grepl("^HLA-|^BTNL2$|^ZSCAN31$|^MICB$|^TRIM40$|^HCG27$|^MUC21$|^MUC22$|^MUC20$|^C4A$|^C4B$", gene_symbol)
}

yes_no <- function(x) ifelse(isTRUE(x), "Yes", "No")

# =========================
# 2. S1 LDSC SUMMARY
# =========================
base_lines <- readLines(baseline_log, warn = FALSE)
hm3_lines  <- readLines(hm3_log, warn = FALSE)

obs_res <- extract_main_se(base_lines, "Total Observed scale h2")
int_res <- extract_main_se(base_lines, "^Intercept:")
rat_res <- extract_main_se(base_lines, "^Ratio")

lambda_gc   <- extract_eq_value(hm3_lines, "Lambda GC")
mean_chi2   <- extract_eq_value(hm3_lines, "Mean chi\\^2|Mean Chi\\^2")
max_chi2    <- extract_eq_value(hm3_lines, "Max chi\\^2|Max Chi\\^2")
gws_snps    <- extract_integer_from_line(hm3_lines, "Genome-wide significant SNPs")
snp_written <- extract_integer_from_line(hm3_lines, "Writing summary statistics for")

S1 <- data.frame(
  Metric = c(
    "Observed-scale SNP heritability",
    "LDSC intercept",
    "Attenuation ratio",
    "Lambda GC",
    "Mean chi-square",
    "Max chi-square",
    "Genome-wide significant SNPs",
    "SNPs retained in munged summary statistics"
  ),
  Value = c(
    obs_res["value"],
    int_res["value"],
    rat_res["value"],
    lambda_gc,
    mean_chi2,
    max_chi2,
    gws_snps,
    snp_written
  ),
  SE = c(
    obs_res["se"],
    int_res["se"],
    rat_res["se"],
    NA, NA, NA, NA, NA
  ),
  Source_log = c(
    "M13_LOWBACKPAIN_baselineLD.log",
    "M13_LOWBACKPAIN_baselineLD.log",
    "M13_LOWBACKPAIN_baselineLD.log",
    "M13_LOWBACKPAIN.hm3.log",
    "M13_LOWBACKPAIN.hm3.log",
    "M13_LOWBACKPAIN.hm3.log",
    "M13_LOWBACKPAIN.hm3.log",
    "M13_LOWBACKPAIN.hm3.log"
  ),
  Notes = c(
    "Main observed-scale heritability estimate",
    "Confounding assessment",
    "Proportion of inflation attributable to confounding",
    "Genomic inflation factor",
    "Overall polygenic signal strength",
    "Maximum chi-square statistic",
    "Reported by LDSC after munging",
    "Written to munged summary statistics output"
  ),
  stringsAsFactors = FALSE
)

# =========================
# 3. S2 MAGMA FULL RESULTS
# =========================
map_dt <- read_symbol_map(map_file)

magma <- fread(magma_file) %>%
  rename(ENSGID = GENE,
         Chromosome = CHR,
         Start = START,
         Stop = STOP,
         No_of_SNPs = NSNPS,
         NPARAM = NPARAM,
         Sample_size = N,
         Z_statistic = ZSTAT,
         P_value = P) %>%
  mutate(ENSGID = sub("\\..*$", "", ENSGID)) %>%
  left_join(map_dt, by = "ENSGID") %>%
  mutate(
    gene_symbol = ifelse(is.na(gene_symbol) | gene_symbol == "", ENSGID, gene_symbol)
  ) %>%
  arrange(P_value) %>%
  mutate(
    Rank = row_number(),
    Bonferroni_significant = ifelse(P_value < 0.05 / n(), "Yes", "No")
  ) %>%
  select(
    ENSGID,
    gene_symbol,
    Chromosome,
    Start,
    Stop,
    No_of_SNPs,
    NPARAM,
    Sample_size,
    Z_statistic,
    P_value,
    Rank,
    Bonferroni_significant
  )

S2 <- as.data.frame(magma)

# =========================
# 4. S3 PoPS FULL RESULTS
# =========================
pops <- fread(pops_file) %>%
  mutate(ENSGID = sub("\\..*$", "", ENSGID)) %>%
  left_join(map_dt, by = "ENSGID") %>%
  mutate(
    gene_symbol = ifelse(is.na(gene_symbol) | gene_symbol == "", ENSGID, gene_symbol)
  ) %>%
  arrange(desc(PoPS_Score)) %>%
  mutate(Rank = row_number()) %>%
  select(
    ENSGID,
    gene_symbol,
    PoPS_Score,
    Y,
    Y_proj,
    project_out_covariates_gene,
    feature_selection_gene,
    training_gene,
    Rank
  )

S3 <- as.data.frame(pops)

# =========================
# 5. S4 FULL MR RESULTS
# =========================
mr <- fread(mr_file)

if (!"exposure" %in% names(mr)) stop("MR file must contain 'exposure' column.")

S4 <- mr %>%
  mutate(
    gene_symbol = sub("^.*::", "", exposure),
    Cell_type = cell_type,
    Exposure_ID = exposure,
    MR_method = method,
    No_of_SNPs = nsnp,
    Beta = b,
    SE = se,
    P_value = pval,
    Global_FDR = pval_fdr_global,
    Direction = ifelse(Beta > 0, "Positive", "Negative"),
    MHC_region = ifelse(is_mhc_gene(gene_symbol), "Yes", "No"),
    Significant_after_global_FDR = ifelse(Global_FDR < 0.05, "Yes", "No")
  ) %>%
  arrange(Global_FDR, P_value) %>%
  select(
    Cell_type,
    gene_symbol,
    Exposure_ID,
    MR_method,
    No_of_SNPs,
    Beta,
    SE,
    P_value,
    Global_FDR,
    Direction,
    MHC_region,
    Significant_after_global_FDR
  ) %>%
  as.data.frame()

names(S4)[2] <- "Gene_symbol"

# =========================
# 6. S5 FULL COLOC RESULTS
# =========================
coloc <- fread(coloc_file)

# robust rename
rename_if_exists <- function(dt, from, to) {
  if (from %in% names(dt)) setnames(dt, from, to)
  dt
}

coloc <- as.data.table(coloc)
coloc <- rename_if_exists(coloc, "gene", "Gene_symbol")
coloc <- rename_if_exists(coloc, "cell_type", "Cell_type")
coloc <- rename_if_exists(coloc, "nsnps", "No_of_shared_SNPs")
coloc <- rename_if_exists(coloc, "PP.H0.abf", "PP.H0")
coloc <- rename_if_exists(coloc, "PP.H1.abf", "PP.H1")
coloc <- rename_if_exists(coloc, "PP.H2.abf", "PP.H2")
coloc <- rename_if_exists(coloc, "PP.H3.abf", "PP.H3")
coloc <- rename_if_exists(coloc, "PP.H4.abf", "PP.H4")

required_cols_s5 <- c("Cell_type", "Gene_symbol", "PP.H3", "PP.H4")
missing_s5 <- setdiff(required_cols_s5, names(coloc))
if (length(missing_s5) > 0) stop(paste("Missing required coloc columns:", paste(missing_s5, collapse = ", ")))

if (!"No_of_shared_SNPs" %in% names(coloc)) coloc$No_of_shared_SNPs <- NA

S5 <- coloc %>%
  as.data.frame() %>%
  mutate(
    Colocalization_tier = case_when(
      PP.H4 >= 0.70 ~ "Core",
      PP.H4 >= 0.50 ~ "Supportive",
      TRUE ~ "Lower-priority"
    )
  ) %>%
  arrange(desc(PP.H4)) %>%
  select(
    Cell_type,
    Gene_symbol,
    No_of_shared_SNPs,
    dplyr::any_of(c("PP.H0", "PP.H1", "PP.H2")),
    PP.H3,
    PP.H4,
    Colocalization_tier
  )

# =========================
# 7. S6 FULL INTEGRATED MATRIX
# =========================
if (file.exists(integrated_file)) {
  S6 <- fread(integrated_file) %>% as.data.frame()
} else {
  # rebuild if integrated file is absent
  magma_gene <- S2 %>%
    group_by(gene_symbol) %>%
    summarise(
      ENSGID = ENSGID[which.min(P_value)][1],
      MAGMA_P_value = min(P_value, na.rm = TRUE),
      MAGMA_Z_statistic = Z_statistic[which.min(P_value)][1],
      .groups = "drop"
    )

  pops_gene <- S3 %>%
    group_by(gene_symbol) %>%
    summarise(
      PoPS_score = max(PoPS_Score, na.rm = TRUE),
      .groups = "drop"
    )

  mr_sig_nonmhc <- S4 %>%
    filter(Significant_after_global_FDR == "Yes", MHC_region == "No") %>%
    mutate(
      Cell_type = Cell_type,
      Gene_symbol = Gene_symbol,
      MR_method = MR_method,
      MR_beta = Beta,
      MR_SE = SE,
      MR_P_value = P_value,
      MR_FDR = Global_FDR
    ) %>%
    select(Cell_type, Gene_symbol, MR_method, No_of_SNPs, MR_beta, MR_SE, MR_P_value, MR_FDR)

  S6 <- mr_sig_nonmhc %>%
    left_join(S5 %>% select(Cell_type, Gene_symbol, PP.H3, PP.H4, Colocalization_tier),
              by = c("Cell_type", "Gene_symbol")) %>%
    left_join(magma_gene, by = c("Gene_symbol" = "gene_symbol")) %>%
    left_join(pops_gene, by = c("Gene_symbol" = "gene_symbol")) %>%
    mutate(
      Priority_tier = case_when(
        !is.na(PP.H4) & PP.H4 >= 0.70 ~ "Core",
        !is.na(PP.H4) & PP.H4 >= 0.50 ~ "Supportive",
        TRUE ~ "Lower-priority"
      )
    ) %>%
    arrange(desc(PP.H4), MR_FDR, MR_P_value) %>%
    as.data.frame()
} 

# standardize S6 columns if already exists
if (nrow(S6) > 0) {
  nm <- names(S6)
  names(S6) <- gsub("^cell_type$", "Cell_type", nm)
  names(S6) <- gsub("^gene_symbol$", "Gene_symbol", names(S6))
  names(S6) <- gsub("^ENSGID$", "ENSGID", names(S6))
  names(S6) <- gsub("^method$", "MR_method", names(S6))
  names(S6) <- gsub("^nsnp$", "No_of_SNPs", names(S6))
  names(S6) <- gsub("^b$", "MR_beta", names(S6))
  names(S6) <- gsub("^se$", "MR_SE", names(S6))
  names(S6) <- gsub("^pval$", "MR_P_value", names(S6))
  names(S6) <- gsub("^pval_fdr_global$", "MR_FDR", names(S6))
  names(S6) <- gsub("^MAGMA_P$", "MAGMA_P_value", names(S6))
  names(S6) <- gsub("^MAGMA_Z$", "MAGMA_Z_statistic", names(S6))
  names(S6) <- gsub("^PoPS_Score$", "PoPS_score", names(S6))
  names(S6) <- gsub("^priority_group$", "Priority_tier", names(S6))
}

# =========================
# 8. WRITE OUTPUTS
# =========================
write_table_pair <- function(df, stem) {
  fwrite(df, file.path(out_dir, paste0(stem, ".tsv")), sep = "\t", na = "NA")
  write.csv(df, file.path(out_dir, paste0(stem, ".csv")), row.names = FALSE, na = "")
}

write_table_pair(S1, "Supplementary_Table_S1")
write_table_pair(S2, "Supplementary_Table_S2")
write_table_pair(S3, "Supplementary_Table_S3")
write_table_pair(S4, "Supplementary_Table_S4")
write_table_pair(S5, "Supplementary_Table_S5")
write_table_pair(S6, "Supplementary_Table_S6")

cat("Done.\n")
cat("Output directory:\n", out_dir, "\n")
cat("Generated files:\n")
print(list.files(out_dir, full.names = TRUE))