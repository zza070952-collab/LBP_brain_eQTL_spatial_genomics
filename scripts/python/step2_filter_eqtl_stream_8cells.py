import csv
import gzip
import io
import os
import subprocess

CELL_CONFIG = [
    ("Astrocytes_controls_only_dataset.tar.gz", "Astrocytes"),
    ("Endothelial_cells_controls_only_dataset.tar.gz", "Endothelial_cells"),
    ("Excitatory_Neurons_controls_only_dataset.tar.gz", "Excitatory_Neurons"),
    ("Inhibitory_Neurons_controls_only_dataset.tar.gz", "Inhibitory_Neurons"),
    ("Microglia_controls_only_dataset.tar.gz", "Microglia"),
    ("Oligodendrocytes_controls_only_dataset.tar.gz", "Oligodendrocytes"),
    ("OPCs_controls_only_dataset.tar.gz", "OPCs"),
    ("Pericytes_controls_only_dataset.tar.gz", "Pericytes"),
]

IN_DIR = "/home/asset/CLBP_brain_eQTL/00_raw/exposure_eqtl"
OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered"
LOG_DIR = "/home/asset/CLBP_brain_eQTL/05_logs/preprocess"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)

P_THRESHOLD = 5e-8

summary_rows = []

for tar_name, cell_dir in CELL_CONFIG:
    tar_path = os.path.join(IN_DIR, tar_name)
    out_path = os.path.join(OUT_DIR, f"{cell_dir}.p5e8.tsv.gz")

    n_total = 0
    n_keep = 0
    header_written = False
    writer = None
    out_fields = None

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

    summary_rows.append((cell_dir, n_total, n_keep))
    print(f"{cell_dir}: total={n_total}, keep_p_lt_5e8={n_keep}")

summary_path = os.path.join(LOG_DIR, "step2_filter_eqtl_stream_8cells_summary.tsv")
with open(summary_path, "w") as f:
    f.write("cell_type\ttotal_rows\tkeep_p_lt_5e8\n")
    for cell_dir, n_total, n_keep in summary_rows:
        f.write(f"{cell_dir}\t{n_total}\t{n_keep}\n")

print(f"\nSummary written to: {summary_path}")
