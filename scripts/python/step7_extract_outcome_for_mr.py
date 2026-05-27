import csv
import gzip
import glob
import os

CLUMP_DIR = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/01_exposure_clumped"
OUTCOME_IN = "/home/asset/CLBP_brain_eQTL/04_results/00_prep/finngen_standardized/M13_LOWBACKPAIN.rsid_ready.tsv.gz"
OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/02_outcome_subset"
LOG_DIR = "/home/asset/CLBP_brain_eQTL/05_logs/preprocess"

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)

clumped_files = glob.glob(os.path.join(CLUMP_DIR, "*.clumped.tsv.gz"))
snp_set = set()

for fp in clumped_files:
    with gzip.open(fp, "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            snp_set.add(row["SNP"])

out_path = os.path.join(OUT_DIR, "M13_LOWBACKPAIN.outcome_for_mr.tsv.gz")
summary_path = os.path.join(LOG_DIR, "step7_extract_outcome_for_mr_summary.txt")

n_total = 0
n_keep = 0

with gzip.open(OUTCOME_IN, "rt") as fin, gzip.open(out_path, "wt") as fout:
    reader = csv.DictReader(fin, delimiter="\t")
    writer = csv.DictWriter(fout, fieldnames=reader.fieldnames, delimiter="\t")
    writer.writeheader()

    for row in reader:
        n_total += 1
        if row["SNP"] in snp_set:
            writer.writerow(row)
            n_keep += 1

with open(summary_path, "w") as f:
    f.write(f"clumped_files={len(clumped_files)}\n")
    f.write(f"unique_exposure_snps={len(snp_set)}\n")
    f.write(f"outcome_rows_scanned={n_total}\n")
    f.write(f"outcome_rows_kept={n_keep}\n")
    f.write(f"output_file={out_path}\n")

print(f"clumped_files={len(clumped_files)}")
print(f"unique_exposure_snps={len(snp_set)}")
print(f"outcome_rows_scanned={n_total}")
print(f"outcome_rows_kept={n_keep}")
print(f"output_file={out_path}")
