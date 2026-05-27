from pathlib import Path
import pandas as pd
import scanpy as sc

outdir = Path("/home/asset/CLBP_brain_eQTL/04_results/07_tables")
outdir.mkdir(parents=True, exist_ok=True)

configs = [
    {
        "sample": "GSM6919906_V160-CGND-HRA-02636-D",
        "h5ad": "/home/asset/CLBP_brain_eQTL/00_raw/human_spinal_STDS0000184_test/GSM6919906_V160-CGND-HRA-02636-D_10xVisium_processed.h5ad",
        "clusters": {
            "4": "neuronal-like spinal cluster",
            "2": "astroglial-enriched cluster",
        },
    },
    {
        "sample": "GSM6919909_V225-CGND-HRC-00022-A",
        "h5ad": "/home/asset/CLBP_brain_eQTL/00_raw/human_spinal_STDS0000184_test/GSM6919909_V225-CGND-HRC-00022-A_10xVisium_processed.h5ad",
        "clusters": {
            "5": "neuronal-like spinal cluster",
            "2": "mitochondrial-high secondary hotspot cluster",
        },
    },
]

all_rows = []

for cfg in configs:
    adata = sc.read_h5ad(cfg["h5ad"])
    cluster_sizes = adata.obs["clusters"].astype(str).value_counts().to_dict()

    for cluster_id, label in cfg["clusters"].items():
        try:
            df = sc.get.rank_genes_groups_df(adata, group=cluster_id)
        except:
            df = sc.get.rank_genes_groups_df(adata, group=int(cluster_id))

        df = df.copy().head(20)
        df["sample"] = cfg["sample"]
        df["annotation_raw"] = str(cluster_id)
        df["cluster_size"] = cluster_sizes.get(str(cluster_id), None)
        df["biological_label"] = label
        df["marker_rank"] = range(1, len(df) + 1)

        rename_map = {
            "names": "gene",
            "scores": "marker_score",
            "logfoldchanges": "logfoldchange",
            "pvals_adj": "p_adj",
        }
        for old, new in rename_map.items():
            if old in df.columns:
                df = df.rename(columns={old: new})

        keep = [
            "sample",
            "annotation_raw",
            "cluster_size",
            "biological_label",
            "marker_rank",
            "gene",
            "marker_score",
            "logfoldchange",
            "p_adj",
        ]
        df = df[keep]
        all_rows.append(df)

merged = pd.concat(all_rows, ignore_index=True)

csv_path = outdir / "Supplementary_Table_S8_human_spinal_cluster_markers.csv"
xlsx_path = outdir / "Supplementary_Table_S8_human_spinal_cluster_markers.xlsx"

merged.to_csv(csv_path, index=False)
with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
    merged.to_excel(writer, sheet_name="Table_S8", index=False)

print("Saved:")
print(csv_path)
print(xlsx_path)
print(merged.head(30).to_string(index=False))