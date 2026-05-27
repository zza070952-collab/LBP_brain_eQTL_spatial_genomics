import csv
import gzip
import math
import os

IN_PATH = "/home/asset/CLBP_brain_eQTL/04_results/00_prep/finngen_standardized/M13_LOWBACKPAIN.rsid_ready.tsv.gz"
OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/00_prep/finngen_standardized"
LOG_DIR = "/home/asset/CLBP_brain_eQTL/05_logs/preprocess"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)

ldsc_out = os.path.join(OUT_DIR, "M13_LOWBACKPAIN.ldsc_input.tsv.gz")
magma_pval_out = os.path.join(OUT_DIR, "M13_LOWBACKPAIN.magma_input.tsv")
magma_loc_out = os.path.join(OUT_DIR, "M13_LOWBACKPAIN.snp_loc.tsv")
summary_out = os.path.join(LOG_DIR, "step3_prepare_lbp_ldsc_magma_summary.txt")

best = {}
n_total = 0
n_kept = 0
n_bad_p = 0
n_bad_chr = 0
n_dup = 0

with gzip.open(IN_PATH, "rt") as fin:
    reader = csv.DictReader(fin, delimiter="\t")
    for row in reader:
        n_total += 1
        snp = row["SNP"].strip()
        if snp == "" or not snp.startswith("rs"):
            continue

        try:
            p = float(row["pval"])
        except Exception:
            n_bad_p += 1
            continue

        if math.isnan(p) or p <= 0 or p > 1:
            if p == 0:
                p = 1e-300
            else:
                n_bad_p += 1
                continue

        chr_raw = row["chr"].strip()
        try:
            chrom = int(chr_raw.replace("chr", ""))
        except Exception:
            n_bad_chr += 1
            continue

        if chrom < 1 or chrom > 22:
            n_bad_chr += 1
            continue

        try:
            bp = int(row["pos"])
            beta = float(row["beta"])
            se = float(row["se"])
            eaf = float(row["eaf"])
            n_case = int(row["n_case"])
            n_control = int(row["n_control"])
        except Exception:
            continue

        rec = {
            "SNP": snp,
            "CHR": chrom,
            "BP": bp,
            "A1": row["effect_allele"].strip(),
            "A2": row["other_allele"].strip(),
            "P": p,
            "BETA": beta,
            "SE": se,
            "FRQ": eaf,
            "N": n_case + n_control,
            "variant_id": row["variant_id"].strip(),
            "rsid_status": row["rsid_status"].strip(),
        }

        if snp in best:
            n_dup += 1
            if p < best[snp]["P"]:
                best[snp] = rec
        else:
            best[snp] = rec

n_kept = len(best)

with gzip.open(ldsc_out, "wt") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["SNP", "A1", "A2", "P", "N", "BETA", "SE", "FRQ"])
    for snp in sorted(best):
        r = best[snp]
        writer.writerow([r["SNP"], r["A1"], r["A2"], r["P"], r["N"], r["BETA"], r["SE"], r["FRQ"]])

with open(magma_pval_out, "w") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["SNP", "P", "N"])
    for snp in sorted(best):
        r = best[snp]
        writer.writerow([r["SNP"], r["P"], r["N"]])

with open(magma_loc_out, "w") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["SNP", "CHR", "BP"])
    for snp in sorted(best):
        r = best[snp]
        writer.writerow([r["SNP"], r["CHR"], r["BP"]])

with open(summary_out, "w") as f:
    f.write(f"input_file\t{IN_PATH}\n")
    f.write(f"total_rows\t{n_total}\n")
    f.write(f"unique_snps_kept\t{n_kept}\n")
    f.write(f"duplicate_rows_seen\t{n_dup}\n")
    f.write(f"bad_p_rows\t{n_bad_p}\n")
    f.write(f"bad_chr_rows\t{n_bad_chr}\n")
    f.write(f"ldsc_out\t{ldsc_out}\n")
    f.write(f"magma_pval_out\t{magma_pval_out}\n")
    f.write(f"magma_loc_out\t{magma_loc_out}\n")

print(f"total_rows={n_total}")
print(f"unique_snps_kept={n_kept}")
print(f"duplicate_rows_seen={n_dup}")
print(f"bad_p_rows={n_bad_p}")
print(f"bad_chr_rows={n_bad_chr}")
print(f"ldsc_out={ldsc_out}")
print(f"magma_pval_out={magma_pval_out}")
print(f"magma_loc_out={magma_loc_out}")
