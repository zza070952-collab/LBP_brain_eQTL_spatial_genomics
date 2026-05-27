#!/usr/bin/env bash
set -e

/home/asset/CLBP_brain_eQTL/01_software/magma_v1.07b/magma \
  --annotate \
  --snp-loc /home/asset/CLBP_brain_eQTL/04_results/00_prep/finngen_standardized/M13_LOWBACKPAIN.snp_loc.tsv \
  --gene-loc /home/asset/CLBP_brain_eQTL/00_raw/ref_pops/pops_native_for_magma.loc \
  --out /home/asset/CLBP_brain_eQTL/04_results/02_magma/M13_LOWBACKPAIN_ENSG

/home/asset/CLBP_brain_eQTL/01_software/magma_v1.07b/magma \
  --bfile /home/asset/CLBP_brain_eQTL/00_raw/ref_magma/g1000_eur \
  --pval /home/asset/CLBP_brain_eQTL/04_results/00_prep/finngen_standardized/M13_LOWBACKPAIN.magma_input.tsv N=395745 \
  --gene-annot /home/asset/CLBP_brain_eQTL/04_results/02_magma/M13_LOWBACKPAIN_ENSG.genes.annot \
  --out /home/asset/CLBP_brain_eQTL/04_results/02_magma/M13_LOWBACKPAIN_ENSG
