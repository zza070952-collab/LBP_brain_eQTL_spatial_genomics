import csv
import gzip
import io
import os
import subprocess
import sys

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
OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered"
os.makedirs(OUT_DIR, exist_ok=True)

P_THRESHOLD = 5e-8

if len(sys.argv) != 2:
    print("Usage: python step2_filter_eqtl_onecell.py <CellType>")
    print("Choices:", ", ".join(CELL_CONFIG.keys()))
    sys.exit(1)

cell_dir = sys.argv[1]
if cell_dir not in CELL_CONFIG:
    raise ValueError("Unknown cell type: %s" % cell_dir)

tar_name = CELL_CONFIG[cell_dir]
tar_path = os.path.join(IN_DIR, tar_name)
out_path = os.path.join(OUT_DIR, f"{cell_dir}.p5e8.tsv.gz")

n_total = 0
n_keep = 0
header_written = False
writer = None

with gzip.open(out_path, "wt") as fout:
    for chrom in range(1, 23):
        member = f"{cell_dir}/{cell_dir}_chr{chrom}_controlsonly_associations.csv.gz"
        cmd = f"tar -xOf '{tar_path}' '{member}'"
        proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

        gz = gzip.GzipFile(fileobj=proc.stdout, mode="rb")
        text = io.TextIOWrapper(gz, encoding="utf-8")
        reader = csv.DictReader(text)

        if not header_written:
            out_fields = reader.fieldnames
            writer = csv.DictWriter(fout, fieldnames=out_fields, delimiter="\t")
            writer.writeheader()
            header_written = True

        for row in reader:
            n_total += 1
            try:
                p = float(row["p.value"])
            except Exception:
                continue
            if p < P_THRESHOLD:
                writer.writerow(row)
                n_keep += 1

        proc.stdout.close()
        stderr = proc.stderr.read().decode("utf-8", errors="ignore")
        return_code = proc.wait()
        if return_code != 0:
            raise RuntimeError(f"[{cell_dir}] failed extracting {member}\n{stderr}")

print(f"{cell_dir}: total={n_total}, keep_p_lt_5e8={n_keep}")
print(f"Output: {out_path}")
