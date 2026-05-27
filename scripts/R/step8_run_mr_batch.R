library(data.table)
library(dplyr)
library(TwoSampleMR)

clump_dir <- "/home/asset/CLBP_brain_eQTL/04_results/04_mr/01_exposure_clumped"
outcome_file <- "/home/asset/CLBP_brain_eQTL/04_results/04_mr/02_outcome_subset/M13_LOWBACKPAIN.outcome_for_mr.tsv.gz"
out_dir <- "/home/asset/CLBP_brain_eQTL/04_results/04_mr/03_mr_results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clump_files <- list.files(clump_dir, pattern = "\\.clumped\\.tsv\\.gz$", full.names = TRUE)
outcome_dt <- fread(cmd = paste("zcat", outcome_file))

format_outcome_tbl <- function(dt) {
  dt %>%
    transmute(
      SNP = SNP,
      beta.outcome = as.numeric(beta),
      se.outcome = as.numeric(se),
      pval.outcome = as.numeric(pval),
      effect_allele.outcome = effect_allele,
      other_allele.outcome = other_allele,
      eaf.outcome = as.numeric(eaf),
      chr.outcome = as.integer(chr),
      pos.outcome = as.integer(pos),
      samplesize.outcome = as.integer(n_case) + as.integer(n_control),
      outcome = trait,
      id.outcome = trait
    )
}

run_one_file <- function(fp, outcome_dt) {
  cell_name <- sub("\\.clumped\\.tsv\\.gz$", "", basename(fp))
  exp_dt <- fread(cmd = paste("zcat", fp))

  exp_fmt <- exp_dt %>%
    transmute(
      SNP = SNP,
      beta.exposure = as.numeric(beta.exposure),
      se.exposure = as.numeric(se.exposure),
      pval.exposure = as.numeric(pval.exposure),
      effect_allele.exposure = effect_allele.exposure,
      other_allele.exposure = other_allele.exposure,
      eaf.exposure = as.numeric(eaf.exposure),
      chr.exposure = as.integer(chr.exposure),
      pos.exposure = as.integer(pos.exposure),
      samplesize.exposure = as.integer(samplesize.exposure),
      exposure = exposure,
      id.exposure = id.exposure,
      F.exposure = as.numeric(F.exposure)
    )

  # outcome 只保留这些 SNP
  out_sub <- outcome_dt %>% filter(SNP %in% exp_fmt$SNP)
  out_fmt <- format_outcome_tbl(out_sub)

  harmonised <- harmonise_data(
    exposure_dat = exp_fmt,
    outcome_dat = out_fmt,
    action = 2
  )

  harmonised <- harmonised %>% filter(mr_keep)

  if (nrow(harmonised) == 0) {
    return(list(
      mr = data.frame(),
      het = data.frame(),
      pleio = data.frame(),
      harmonised = data.frame()
    ))
  }

  results_list <- list()
  het_list <- list()
  pleio_list <- list()
  harm_list <- list()

  exposures <- unique(harmonised$exposure)

  for (ex in exposures) {
    d <- harmonised %>% filter(exposure == ex)

    nsnp <- length(unique(d$SNP))
    methods <- if (nsnp == 1) {
      c("mr_wald_ratio")
    } else if (nsnp == 2) {
      c("mr_ivw", "mr_weighted_median")
    } else {
      c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
    }

    mr_res <- mr(d, method_list = methods)
    mr_res$cell_type <- cell_name
    mr_res$nsnp_input <- nsnp
    results_list[[ex]] <- mr_res

    if (nsnp >= 2) {
      h <- mr_heterogeneity(d)
      h$cell_type <- cell_name
      het_list[[ex]] <- h
    }

    if (nsnp >= 3) {
      p <- mr_pleiotropy_test(d)
      p$cell_type <- cell_name
      pleio_list[[ex]] <- p
    }

    d$cell_type <- cell_name
    harm_list[[ex]] <- d
  }

  list(
    mr = bind_rows(results_list),
    het = bind_rows(het_list),
    pleio = bind_rows(pleio_list),
    harmonised = bind_rows(harm_list)
  )
}

all_mr <- list()
all_het <- list()
all_pleio <- list()
all_harm <- list()

for (fp in clump_files) {
  cat("Running:", fp, "\n")
  res <- run_one_file(fp, outcome_dt)
  all_mr[[fp]] <- res$mr
  all_het[[fp]] <- res$het
  all_pleio[[fp]] <- res$pleio
  all_harm[[fp]] <- res$harmonised
}

mr_tbl <- bind_rows(all_mr)
het_tbl <- bind_rows(all_het)
pleio_tbl <- bind_rows(all_pleio)
harm_tbl <- bind_rows(all_harm)

if (nrow(mr_tbl) > 0) {
  mr_tbl <- mr_tbl %>%
    mutate(
      pval_fdr_global = p.adjust(pval, method = "BH")
    )
}

fwrite(mr_tbl, file.path(out_dir, "MR_results_all.tsv"), sep = "\t")
fwrite(het_tbl, file.path(out_dir, "MR_heterogeneity_all.tsv"), sep = "\t")
fwrite(pleio_tbl, file.path(out_dir, "MR_pleiotropy_all.tsv"), sep = "\t")
fwrite(harm_tbl, file.path(out_dir, "MR_harmonised_all.tsv"), sep = "\t")

cat("Done.\n")
cat("MR rows:", nrow(mr_tbl), "\n")
cat("Harmonised rows:", nrow(harm_tbl), "\n")