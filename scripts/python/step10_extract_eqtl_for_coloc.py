import csv
import gzip
import io
import os
import subprocess
import pandas as pd

shortlist = pd.read_csv(
    "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/MR_results_sig_fdr05_nonMHC.tsv",
    sep="\t"
)

CELL_CONFIG = {
    "Astrocytes": "Astrocytes_controls_only_dataset.tar.gz",
    "Endothelial_cells": "Endothelial_cells_controls_only_dataset.tar.gz",
    "Excitatory_Neurons": "Excitatory_Neurons_controls_only_dataset.tar.gz",
    "Inhibitory_Neurons": "Inhibitory_Neurons_controls_only_dataset.tar.gz",
    "Microglia": "Microglia_controls_only_dataset.tar.gz",
    "Oligodendrocytes": "Oligodendrocytes_controls_only_dataset.tar.gz",
    "OPCs": "OPCs_controls_only_dataset.tar.gz",
    "Pericytes": "Pericytes_controls_only_dataset.tar.gz",
}

IN_DIR = "/home/asset/CLBP_brain_eQTL/00_raw/exposure_eqtl"
OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/eqtl_full"
os.makedirs(OUT_DIR, exist_ok=True)

targets = []
for ex in shortlist["exposure"].unique():
    cell_type, gene = ex.split("::", 1)
    targets.append((cell_type, gene))

targets = sorted(set(targets))

for cell_type, gene in targets:
    tar_name = CELL_CONFIG[cell_type]
    tar_path = os.path.join(IN_DIR, tar_name)
    out_path = os.path.join(OUT_DIR, f"{cell_type}__{gene}.tsv.gz")

    header_written = False
    writer = None
    n_keep = 0

    with gzip.open(out_path, "wt") as fout:
        for chrom in range(1, 23):
            member = f"{cell_type}/{cell_type}_chr{chrom}_controlsonly_associations.csv.gz"
            cmd = f"tar -xOf '{tar_path}' '{member}'"
            proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

            gz = gzip.GzipFile(fileobj=proc.stdout, mode="rb")
            text = io.TextIOWrapper(gz, encoding="utf-8")
            reader = csv.DictReader(text)

            if not header_written:
                writer = csv.DictWriter(fout, fieldnames=reader.fieldnames, delimiter="\t")
                writer.writeheader()
                header_written = True

            for row in reader:
                if row["gene"] == gene:
                    writer.writerow(row)
                    n_keep += 1

            proc.stdout.close()
            proc.wait()

    print(cell_type, gene, n_keep, out_path)