import csv
import gzip
import io
import os
import subprocess
import sys

CELL_CONFIG = [
    ("Astrocytes_controls_only_dataset.tar.gz", "Astrocytes"),
    ("Excitatory_Neurons_controls_only_dataset.tar.gz", "Excitatory_Neurons"),
]

IN_DIR = "/home/asset/CLBP_brain_eQTL/00_raw/exposure_eqtl"
OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered"
os.makedirs(OUT_DIR, exist_ok=True)

P_THRESHOLD = 5e-8

for tar_name, cell_dir in CELL_CONFIG:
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
            proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE)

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
                except:
                    continue
                if p < P_THRESHOLD:
                    writer.writerow(row)
                    n_keep += 1

            proc.stdout.close()
            proc.wait()

    print(f"{cell_dir}: total={n_total}, keep_p_lt_5e8={n_keep}")