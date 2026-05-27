import csv
import gzip
import os
import sys

TRAITS = [
    ("finngen_R12_M13_LOWBACKPAIN.gz", "M13_LOWBACKPAIN", 42521, 353224),
    ("finngen_R12_M13_LOWBACKPAINORANDSCIATICA.gz", "M13_LOWBACKPAINORANDSCIATICA", 60099, 440249),
    ("finngen_R12_M13_LUMBAR_PROLAPSE.gz", "M13_LUMBAR_PROLAPSE", 35290, 353224),
]

IN_DIR = "/home/asset/CLBP_brain_eQTL/00_raw/outcome_gwas"
OUT_DIR = "/home/asset/CLBP_brain_eQTL/04_results/00_prep/finngen_standardized"
os.makedirs(OUT_DIR, exist_ok=True)

def parse_first_rsid(rsids: str):
    if rsids is None:
        return "", "missing"
    rsids = rsids.strip()
    if rsids == "" or rsids == "NA":
        return "", "missing"
    parts = [x.strip() for x in rsids.split(",") if x.strip()]
    rs_parts = [x for x in parts if x.startswith("rs")]
    if len(rs_parts) == 0:
        return "", "missing"
    if len(parts) == 1 and len(rs_parts) == 1:
        return rs_parts[0], "single"
    return rs_parts[0], "multi_first"

for gz_name, trait_name, n_case, n_control in TRAITS:
    in_path = os.path.join(IN_DIR, gz_name)
    full_out = os.path.join(OUT_DIR, f"{trait_name}.full_variant.tsv.gz")
    rsid_out = os.path.join(OUT_DIR, f"{trait_name}.rsid_ready.tsv.gz")

    n_total = 0
    n_single = 0
    n_multi = 0
    n_missing = 0

    with gzip.open(in_path, "rt") as fin, \
         gzip.open(full_out, "wt") as fout_full, \
         gzip.open(rsid_out, "wt") as fout_rsid:

        reader = csv.DictReader(fin, delimiter="\t")

        full_fields = [
            "trait", "variant_id", "chr", "pos", "ref", "alt", "rsids",
            "nearest_genes", "pval", "beta", "se", "eaf", "n_case", "n_control"
        ]
        rsid_fields = [
            "trait", "SNP", "rsid_status", "variant_id", "chr", "pos",
            "effect_allele", "other_allele", "beta", "se", "pval", "eaf",
            "n_case", "n_control"
        ]

        full_writer = csv.DictWriter(fout_full, fieldnames=full_fields, delimiter="\t")
        rsid_writer = csv.DictWriter(fout_rsid, fieldnames=rsid_fields, delimiter="\t")

        full_writer.writeheader()
        rsid_writer.writeheader()

        for row in reader:
            n_total += 1

            chrom = row["#chrom"]
            pos = row["pos"]
            ref = row["ref"]
            alt = row["alt"]
            rsids = row["rsids"]
            variant_id = f"{chrom}:{pos}:{ref}:{alt}"

            full_writer.writerow({
                "trait": trait_name,
                "variant_id": variant_id,
                "chr": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "rsids": rsids,
                "nearest_genes": row["nearest_genes"],
                "pval": row["pval"],
                "beta": row["beta"],
                "se": row["sebeta"],
                "eaf": row["af_alt"],
                "n_case": n_case,
                "n_control": n_control,
            })

            snp, rsid_status = parse_first_rsid(rsids)
            if rsid_status == "single":
                n_single += 1
            elif rsid_status == "multi_first":
                n_multi += 1
            else:
                n_missing += 1

            if snp != "":
                rsid_writer.writerow({
                    "trait": trait_name,
                    "SNP": snp,
                    "rsid_status": rsid_status,
                    "variant_id": variant_id,
                    "chr": chrom,
                    "pos": pos,
                    "effect_allele": alt,
                    "other_allele": ref,
                    "beta": row["beta"],
                    "se": row["sebeta"],
                    "pval": row["pval"],
                    "eaf": row["af_alt"],
                    "n_case": n_case,
                    "n_control": n_control,
                })

    print(f"[{trait_name}] total={n_total}, single={n_single}, multi_first={n_multi}, missing={n_missing}")