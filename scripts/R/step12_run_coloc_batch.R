library(data.table)
library(dplyr)
library(coloc)

shortlist <- fread("/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/MR_results_sig_fdr05_nonMHC.tsv")
outcome_dt <- fread(cmd = "zcat /home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/M13_LOWBACKPAIN.outcome_for_coloc.tsv.gz")

eqtl_dir <- "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/eqtl_full"
out_dir <- "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N_eqtl <- 183
N_out <- 42521 + 353224
s_out <- 42521 / N_out

run_one <- function(cell_type, gene) {
  fp <- file.path(eqtl_dir, paste0(cell_type, "__", gene, ".tsv.gz"))
  if (!file.exists(fp)) return(NULL)

  eqtl <- fread(cmd = paste("zcat", fp)) %>%
    transmute(
      SNP = SNP,
      beta.eqtl = as.numeric(beta),
      se.eqtl = abs(as.numeric(beta) / as.numeric(`t.stat`)),
      p.eqtl = as.numeric(`p.value`),
      maf.eqtl = as.numeric(maf),
      ea.eqtl = effect_allele,
      oa.eqtl = other_allele
    )

  out <- outcome_dt %>%
    filter(SNP %in% eqtl$SNP) %>%
    transmute(
      SNP = SNP,
      beta.out = as.numeric(beta),
      se.out = as.numeric(se),
      p.out = as.numeric(pval),
      maf.out = as.numeric(eaf),
      ea.out = effect_allele,
      oa.out = other_allele
    )

  dat <- inner_join(eqtl, out, by = "SNP")

  if (nrow(dat) < 20) return(NULL)

  dat <- dat %>%
    mutate(
      flip = ea.eqtl == oa.out & oa.eqtl == ea.out,
      same = ea.eqtl == ea.out & oa.eqtl == oa.out
    ) %>%
    filter(flip | same) %>%
    mutate(beta.out = ifelse(flip, -beta.out, beta.out))

  if (nrow(dat) < 20) return(NULL)

  varbeta.eqtl <- dat$se.eqtl^2
  varbeta.out <- dat$se.out^2

  sdY_eqtl <- coloc:::sdY.est(varbeta.eqtl, dat$maf.eqtl, N_eqtl)

  ds1 <- list(
  beta = dat$beta.eqtl,
  varbeta = varbeta.eqtl,
  snp = dat$SNP,
  position = seq_len(nrow(dat)),
  MAF = dat$maf.eqtl,
  N = N_eqtl,
  type = "quant",
  sdY = sdY_eqtl
 )

  ds2 <- list(
    beta = dat$beta.out,
    varbeta = varbeta.out,
    snp = dat$SNP,
    position = seq_len(nrow(dat)),
    MAF = dat$maf.out,
    N = N_out,
    s = s_out,
    type = "cc"
 )

  res <- coloc.abf(dataset1 = ds1, dataset2 = ds2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)

  data.frame(
    cell_type = cell_type,
    gene = gene,
    exposure = paste(cell_type, gene, sep = "::"),
    nsnps = nrow(dat),
    PP.H0 = res$summary["PP.H0.abf"],
    PP.H1 = res$summary["PP.H1.abf"],
    PP.H2 = res$summary["PP.H2.abf"],
    PP.H3 = res$summary["PP.H3.abf"],
    PP.H4 = res$summary["PP.H4.abf"]
  )
}

res_list <- list()

for (ex in unique(shortlist$exposure)) {
  cell_type <- sub("::.*$", "", ex)
  gene <- sub("^.*::", "", ex)
  cat("Running coloc:", ex, "\n")
  tmp <- run_one(cell_type, gene)
  if (!is.null(tmp)) res_list[[ex]] <- tmp
}

coloc_tbl <- bind_rows(res_list) %>% arrange(desc(PP.H4))
fwrite(coloc_tbl, file.path(out_dir, "coloc_results_nonMHC.tsv"), sep = "\t")