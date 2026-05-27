import csv
import gzip
import os
from collections import defaultdict

CELL_FILES = {
    "Astrocytes": "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered/Astrocytes.p5e8.tsv.gz",
    "Endothelial_cells": "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered/Endothelial_cells.p5e8.tsv.gz",
    "Excitatory_Neurons": "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered/Excitatory_Neurons.p5e8.tsv.gz",
    "Inhibitory_Neurons": "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered/Inhibitory_Neurons.p5e8.tsv.gz",
    "Microglia": "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered/Microglia.p5e8.tsv.gz",
    "Oligodendrocytes": "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered/Oligodendrocytes.p5e8.tsv.gz",
    "OPCs": "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered/OPCs.p5e8.tsv.gz",
    "Pericytes": "/home/asset/CLBP_brain_eQTL/04_results/00_prep/eqtl_filtered/Pericytes.p5e8.tsv.gz",
}

OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/04_mr/00_exposure_clean"
LOG_DIR = "/home/asset/CLBP_brain_eQTL/05_logs/preprocess"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)

SAMPLE_SIZE = 183

summary_path = os.path.join(LOG_DIR, "step5_prepare_eqtl_exposure_clean_summary.tsv")
summary_rows = []

for cell_type, in_path in CELL_FILES.items():
    best = {}
    n_in = 0
    n_bad = 0

    with gzip.open(in_path, "rt") as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        for row in reader:
            n_in += 1
            try:
                snp = row["SNP"].strip()
                gene = row["gene"].strip()
                beta = float(row["beta"])
                tstat = float(row["t.stat"])
                pval = float(row["p.value"])
                maf = float(row["maf"])
                chrom = row["chrom"].replace("chr", "").strip()
                pos = int(row["position"])
                ea = row["effect_allele"].strip()
                oa = row["other_allele"].strip()
            except Exception:
                n_bad += 1
                continue

            if gene == "" or snp == "":
                n_bad += 1
                continue

            try:
                chrom_int = int(chrom)
            except Exception:
                n_bad += 1
                continue

            if chrom_int < 1 or chrom_int > 22:
                continue

            if maf < 0.01 or maf > 0.99:
                continue

            if tstat == 0:
                continue

            se = abs(beta / tstat)
            F_stat = tstat * tstat

            key = (gene, snp)
            rec = {
                "cell_type": cell_type,
                "gene": gene,
                "SNP": snp,
                "beta.exposure": beta,
                "se.exposure": se,
                "pval.exposure": pval,
                "effect_allele.exposure": ea,
                "other_allele.exposure": oa,
                "eaf.exposure": maf,
                "chr.exposure": chrom_int,
                "pos.exposure": pos,
                "samplesize.exposure": SAMPLE_SIZE,
                "t_stat.exposure": tstat,
                "F.exposure": F_stat,
                "id.exposure": f"{cell_type}::{gene}",
                "exposure": f"{cell_type}::{gene}",
            }

            if key not in best or pval < best[key]["pval.exposure"]:
                best[key] = rec

    out_path = os.path.join(OUT_DIR, f"{cell_type}.clean.tsv.gz")
    fieldnames = [
        "cell_type", "gene", "SNP", "beta.exposure", "se.exposure", "pval.exposure",
        "effect_allele.exposure", "other_allele.exposure", "eaf.exposure",
        "chr.exposure", "pos.exposure", "samplesize.exposure",
        "t_stat.exposure", "F.exposure", "id.exposure", "exposure"
    ]

    with gzip.open(out_path, "wt") as fout:
        writer = csv.DictWriter(fout, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for key in sorted(best):
            writer.writerow(best[key])

    gene_counts = defaultdict(int)
    for rec in best.values():
        gene_counts[rec["gene"]] += 1

    summary_rows.append({
        "cell_type": cell_type,
        "input_rows": n_in,
        "bad_rows": n_bad,
        "unique_gene_snp_pairs": len(best),
        "unique_genes": len(gene_counts),
        "genes_with_ge2_snps": sum(1 for g in gene_counts if gene_counts[g] >= 2),
        "output_file": out_path,
    })

with open(summary_path, "w") as f:
    f.write("cell_type\tinput_rows\tbad_rows\tunique_gene_snp_pairs\tunique_genes\tgenes_with_ge2_snps\toutput_file\n")
    for r in summary_rows:
        f.write(
            f"{r['cell_type']}\t{r['input_rows']}\t{r['bad_rows']}\t{r['unique_gene_snp_pairs']}\t"
            f"{r['unique_genes']}\t{r['genes_with_ge2_snps']}\t{r['output_file']}\n"
        )

print(f"Summary written to: {summary_path}")
for r in summary_rows:
    print(r)
