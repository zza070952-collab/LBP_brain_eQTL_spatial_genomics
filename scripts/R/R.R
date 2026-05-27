

# 1. 载入本地安装工具
library(remotes)

# 2. 安装第一个依赖包 ieugwasr
install_local("/home/asset/CLBP_brain_eQTL/03_scripts_R/ieugwasr-master.zip", upgrade = "never")

# 3. 安装第二个依赖包 MR-PRESSO
install_local("/home/asset/CLBP_brain_eQTL/03_scripts_R/MR-PRESSO-master.zip", upgrade = "never")

# 4. 安装终极主程序 TwoSampleMR
install_local("/home/asset/CLBP_brain_eQTL/03_scripts_R/TwoSampleMR-master.zip", upgrade = "never")


# 1. 补齐 MRMix 包
install_local("/home/asset/CLBP_brain_eQTL/03_scripts_R/MRMix-master.zip", upgrade = "never")

# 1. 强制安装 RadialMR（禁止它偷偷联网）
install_local("/home/asset/CLBP_brain_eQTL/03_scripts_R/RadialMR-master.zip", dependencies = FALSE, upgrade = "never")

# 2. 强制安装终极主程序 TwoSampleMR（禁止偷偷联网）
install_local("/home/asset/CLBP_brain_eQTL/03_scripts_R/TwoSampleMR-master.zip", dependencies = FALSE, upgrade = "never")

library(TwoSampleMR)

#######step9########
source("/home/asset/CLBP_brain_eQTL/03_scripts_R/step8_run_mr_batch.R")

mr <- data.table::fread("/home/asset/CLBP_brain_eQTL/04_results/04_mr/03_mr_results/MR_results_all.tsv")
head(mr)
mr[order(pval_fdr_global)][1:20]
table(mr$cell_type)

#######step9########
dir.create("/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc", recursive = TRUE, showWarnings = FALSE)

source("/home/asset/CLBP_brain_eQTL/03_scripts_R/step9_make_coloc_shortlist.R")





args(coloc:::sdY.est)
coloc:::sdY.est(c(0.01, 0.02), c(0.2, 0.3), 183)
source("/home/asset/CLBP_brain_eQTL/03_scripts_R/step12_run_coloc_batch.R")





