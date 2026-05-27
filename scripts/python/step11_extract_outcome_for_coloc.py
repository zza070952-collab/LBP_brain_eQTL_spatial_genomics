import csv
import gzip
import glob
import os

EQTL_DIR = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/eqtl_full"
OUTCOME_IN = "/home/asset/CLBP_brain_eQTL/04_results/00_prep/finngen_standardized/M13_LOWBACKPAIN.rsid_ready.tsv.gz"
OUT_PATH = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/04_coloc/M13_LOWBACKPAIN.outcome_for_coloc.tsv.gz"

snp_set = set()
for fp in glob.glob(os.path.join(EQTL_DIR, "*.tsv.gz")):
    with gzip.open(fp, "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            snp_set.add(row["SNP"])

with gzip.open(OUTCOME_IN, "rt") as fin, gzip.open(OUT_PATH, "wt") as fout:
    reader = csv.DictReader(fin, delimiter="\t")
    writer = csv.DictWriter(fout, fieldnames=reader.fieldnames, delimiter="\t")
    writer.writeheader()
    for row in reader:
        if row["SNP"] in snp_set:
            writer.writerow(row)

print("unique_snps_for_coloc =", len(snp_set))
print("output =", OUT_PATH)