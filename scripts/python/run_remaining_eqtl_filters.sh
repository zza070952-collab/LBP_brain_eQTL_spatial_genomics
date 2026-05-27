#!/usr/bin/env bash
source /home/asset/miniconda3/etc/profile.d/conda.sh
conda activate pops_env

for cell in Endothelial_cells Inhibitory_Neurons Microglia Oligodendrocytes OPCs Pericytes
do
  echo "[$(date)] Start ${cell}"
  python /home/asset/CLBP_brain_eQTL/02_scripts_py/step2_filter_eqtl_onecell.py "${cell}" \
    > /home/asset/CLBP_brain_eQTL/05_logs/preprocess/${cell}.p5e8.log 2>&1
  echo "[$(date)] Done ${cell}"
done
