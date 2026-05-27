#!/usr/bin/env bash
set -euo pipefail

source /home/asset/miniconda3/etc/profile.d/conda.sh
conda activate gsmap_310
export LD_LIBRARY_PATH=/home/asset/miniconda3/envs/gsmap_310/lib:$LD_LIBRARY_PATH

WORKDIR=/home/asset/CLBP_brain_eQTL/04_results/08_gsmap/02_human_spinal_5699
SAMPLE=GSM6919909_V225-CGND-HRC-00022-A_processed
LOG=/home/asset/CLBP_brain_eQTL/05_logs/gsmap/human_spinal_5699_step3.log

BFILE_ROOT=/home/asset/CLBP_brain_eQTL/00_raw/ref_gsmap/LD_Reference_Panel/1000G_EUR_Phase3_plink/1000G.EUR.QC
KEEP_SNP_ROOT=/home/asset/CLBP_brain_eQTL/00_raw/ref_gsmap/LDSC_resource/hapmap3_snps/hm
GTF=/home/asset/CLBP_brain_eQTL/00_raw/ref_gsmap/genome_annotation/gtf/gencode.v46lift37.basic.annotation.gtf

mkdir -p "$(dirname "$LOG")"

echo "===== Step3 start: $(date) =====" >> "$LOG"

for CHROM in {1..22}
do
  echo "[`date`] chr${CHROM} start" >> "$LOG"
  python -m gsMap run_generate_ldscore \
    --workdir "$WORKDIR" \
    --sample_name "$SAMPLE" \
    --chrom "$CHROM" \
    --bfile_root "$BFILE_ROOT" \
    --keep_snp_root "$KEEP_SNP_ROOT" \
    --gtf_annotation_file "$GTF" \
    --gene_window_size 50000 \
    >> "$LOG" 2>&1
  echo "[`date`] chr${CHROM} done" >> "$LOG"
done

echo "===== Step3 finished: $(date) =====" >> "$LOG"
