#!/usr/bin/env bash
source /home/asset/miniconda3/etc/profile.d/conda.sh
conda activate gsmap_310
export LD_LIBRARY_PATH=/home/asset/miniconda3/envs/gsmap_310/lib:$LD_LIBRARY_PATH

for CHROM in {1..22}
do
  echo "[`date`] chr${CHROM} start"
  python -m gsMap run_generate_ldscore \
    --workdir /home/asset/CLBP_brain_eQTL/04_results/08_gsmap/01_main \
    --sample_name E16.5_E1S1_MOSTA \
    --chrom ${CHROM} \
    --bfile_root /home/asset/CLBP_brain_eQTL/00_raw/ref_gsmap/LD_Reference_Panel/1000G_EUR_Phase3_plink/1000G.EUR.QC \
    --keep_snp_root /home/asset/CLBP_brain_eQTL/00_raw/ref_gsmap/LDSC_resource/hapmap3_snps/hm \
    --gtf_annotation_file /home/asset/CLBP_brain_eQTL/00_raw/ref_gsmap/genome_annotation/gtf/gencode.v46lift37.basic.annotation.gtf \
    --gene_window_size 50000 \
    >> /home/asset/CLBP_brain_eQTL/05_logs/gsmap/step3_ldscore.log 2>&1
  echo "[`date`] chr${CHROM} done"
done
