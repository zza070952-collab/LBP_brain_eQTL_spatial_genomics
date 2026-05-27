import csv
import gzip
import os
import subprocess
import sys
import tempfile
from collections import defaultdict

if len(sys.argv) != 2:
    print("Usage: python step6_clump_eqtl_onecell.py <CellType>")
    sys.exit(1)

cell_type = sys.argv[1]

IN_DIR = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/00_exposure_clean"
OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/01_exposure_clumped"
TMP_DIR = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/tmp_clump"
LOG_DIR = "/home/asset/CLBP_brain_eQTL/05_logs/preprocess"
BFILE = "/home/asset/CLBP_brain_eQTL/00_raw/ref_magma/g1000_eur"

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)

in_path = os.path.join(IN_DIR, f"{cell_type}.clean.tsv.gz")
out_path = os.path.join(OUT_DIR, f"{cell_type}.clumped.tsv.gz")
summary_path = os.path.join(LOG_DIR, f"{cell_type}.clump_summary.txt")

rows_by_gene = defaultdict(list)

with gzip.open(in_path, "rt") as fin:
    reader = csv.DictReader(fin, delimiter="\t")
    fieldnames = reader.fieldnames
    for row in reader:
        rows_by_gene[row["gene"]].append(row)

selected_rows = []
n_genes = 0
n_single = 0
n_multi = 0
n_failed = 0

for gene, rows in rows_by_gene.items():
    n_genes += 1
    if len(rows) == 1:
        selected_rows.append(rows[0])
        n_single += 1
        continue

    n_multi += 1
    with tempfile.TemporaryDirectory(dir=TMP_DIR) as td:
        pfile = os.path.join(td, "gene_pvals.txt")
        outpref = os.path.join(td, "plink_clump")

        with open(pfile, "w") as f:
            f.write("SNP\tP\n")
            for r in rows:
                f.write(f"{r['SNP']}\t{r['pval.exposure']}\n")

        cmd = [
            "plink",
            "--bfile", BFILE,
            "--clump", pfile,
            "--clump-snp-field", "SNP",
            "--clump-field", "P",
            "--clump-p1", "5e-8",
            "--clump-p2", "1e-5",
            "--clump-r2", "0.001",
            "--clump-kb", "10000",
            "--out", outpref,
            "--allow-no-sex",
            "--silent"
        ]
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

        clumped_path = outpref + ".clumped"
        if proc.returncode != 0 or (not os.path.exists(clumped_path)):
            n_failed += 1
            best_row = sorted(rows, key=lambda x: float(x["pval.exposure"]))[0]
            selected_rows.append(best_row)
            continue

        keep_snps = set()
        with open(clumped_path, "r") as f:
            for line in f:
                if line.startswith("CHR"):
                    continue
                parts = line.strip().split()
                if len(parts) >= 3:
                    keep_snps.add(parts[2])

        if len(keep_snps) == 0:
            best_row = sorted(rows, key=lambda x: float(x["pval.exposure"]))[0]
            selected_rows.append(best_row)
        else:
            for r in rows:
                if r["SNP"] in keep_snps:
                    selected_rows.append(r)

selected_rows = sorted(selected_rows, key=lambda x: (x["gene"], x["SNP"]))

with gzip.open(out_path, "wt") as fout:
    writer = csv.DictWriter(fout, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    for row in selected_rows:
        writer.writerow(row)

with open(summary_path, "w") as f:
    f.write(f"cell_type\t{cell_type}\n")
    f.write(f"genes_total\t{n_genes}\n")
    f.write(f"genes_single_snp\t{n_single}\n")
    f.write(f"genes_multi_snp\t{n_multi}\n")
    f.write(f"multi_gene_clump_failed\t{n_failed}\n")
    f.write(f"selected_rows\t{len(selected_rows)}\n")
    f.write(f"output_file\t{out_path}\n")

print(f"cell_type={cell_type}")
print(f"genes_total={n_genes}")
print(f"genes_single_snp={n_single}")
print(f"genes_multi_snp={n_multi}")
print(f"multi_gene_clump_failed={n_failed}")
print(f"selected_rows={len(selected_rows)}")
print(f"output_file={out_path}")
