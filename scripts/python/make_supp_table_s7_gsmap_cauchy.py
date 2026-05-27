from pathlib import Path
import pandas as pd

outdir = Path("/home/asset/CLBP_brain_eQTL/04_results/07_tables")
outdir.mkdir(parents=True, exist_ok=True)

# ---------- Input files ----------
mouse_file = Path("/home/asset/CLBP_brain_eQTL/04_results/08_gsmap/01_main/E16.5_E1S1_MOSTA/cauchy_combination/E16.5_E1S1_MOSTA_LBP_FinnGen.Cauchy.csv.gz")
s5696_file = next(Path("/home/asset/CLBP_brain_eQTL/04_results/08_gsmap/02_human_spinal_5696/GSM6919906_V160-CGND-HRA-02636-D_processed/cauchy_combination").glob("*.csv.gz"))
s5699_file = next(Path("/home/asset/CLBP_brain_eQTL/04_results/08_gsmap/02_human_spinal_5699/GSM6919909_V225-CGND-HRC-00022-A_processed/cauchy_combination").glob("*.csv.gz"))

# ---------- Read ----------
mouse = pd.read_csv(mouse_file)
s5696 = pd.read_csv(s5696_file)
s5699 = pd.read_csv(s5699_file)

# ---------- Standardize ----------
mouse["system"] = "mouse_embryo"
mouse["sample"] = "E16.5_E1S1_MOSTA"
mouse["annotation_raw"] = mouse["annotation"].astype(str)
mouse["biological_label"] = mouse["annotation"].astype(str)
mouse["highlight_in_main_text"] = mouse["annotation"].isin(
    ["Brain", "Spinal cord", "Sympathetic nerve", "Dorsal root ganglion", "Meninges"]
)

label_map_5696 = {
    "4": "neuronal-like spinal cluster",
    "2": "astroglial-enriched cluster",
}
label_map_5699 = {
    "5": "neuronal-like spinal cluster",
    "2": "mitochondrial-high secondary hotspot cluster",
}

for df, sample_name, label_map in [
    (s5696, "GSM6919906_V160-CGND-HRA-02636-D", label_map_5696),
    (s5699, "GSM6919909_V225-CGND-HRC-00022-A", label_map_5699),
]:
    df["system"] = "adult_human_spinal"
    df["sample"] = sample_name
    df["annotation_raw"] = df["annotation"].astype(str)
    df["biological_label"] = df["annotation_raw"].map(label_map).fillna("other/unassigned cluster")
    df["highlight_in_main_text"] = df["annotation_raw"].isin(label_map.keys())

# ---------- Merge ----------
keep_cols = [
    "system",
    "sample",
    "annotation_raw",
    "biological_label",
    "p_cauchy",
    "p_median",
    "highlight_in_main_text",
]

mouse_out = mouse[keep_cols].copy()
s5696_out = s5696[keep_cols].copy()
s5699_out = s5699[keep_cols].copy()

merged = pd.concat([mouse_out, s5696_out, s5699_out], ignore_index=True)

# rank within sample
merged["rank_within_sample"] = (
    merged.groupby("sample")["p_cauchy"]
    .rank(method="dense", ascending=True)
    .astype(int)
)

merged = merged.sort_values(["sample", "rank_within_sample", "p_cauchy"]).reset_index(drop=True)

# ---------- Save ----------
csv_path = outdir / "Supplementary_Table_S7_gsMap_annotation_level_enrichment.csv"
xlsx_path = outdir / "Supplementary_Table_S7_gsMap_annotation_level_enrichment.xlsx"

merged.to_csv(csv_path, index=False)
with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
    merged.to_excel(writer, sheet_name="Table_S7", index=False)

print("Saved:")
print(csv_path)
print(xlsx_path)
print(merged.head(20).to_string(index=False))