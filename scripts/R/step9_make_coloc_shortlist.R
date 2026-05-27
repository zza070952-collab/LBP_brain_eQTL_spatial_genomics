library(data.table)
library(dplyr)

mr <- fread("/home/asset/CLBP_brain_eQTL/04_results/04_mr/03_mr_results/MR_results_all.tsv")

sig <- mr %>%
  filter(pval_fdr_global < 0.05) %>%
  arrange(pval_fdr_global)

fwrite(sig,
       "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/MR_results_sig_fdr05.tsv",
       sep = "\t")

sig_non_mhc <- sig %>%
  filter(
    !grepl("^HLA-|^BTNL2$|^ZSCAN31$", gsub("^.*::", "", exposure))
  )

fwrite(sig_non_mhc,
       "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/MR_results_sig_fdr05_nonMHC.tsv",
       sep = "\t")