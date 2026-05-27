import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

outdir = Path("/home/asset/CLBP_brain_eQTL/06_figures")
outdir.mkdir(parents=True, exist_ok=True)

# ---------- Paths ----------
base_5696 = Path("/home/asset/CLBP_brain_eQTL/04_results/08_gsmap/02_human_spinal_5696/GSM6919906_V160-CGND-HRA-02636-D_processed")
base_5699 = Path("/home/asset/CLBP_brain_eQTL/04_results/08_gsmap/02_human_spinal_5699/GSM6919909_V225-CGND-HRC-00022-A_processed")

# 5696
cauchy_5696 = pd.read_csv(next((base_5696 / "cauchy_combination").glob("*.csv.gz")))
gsmap_5696 = pd.read_csv(next((base_5696 / "report" / "LBP_FinnGen" / "gsMap_plot").glob("*.csv")))
gene_5696 = pd.read_csv(next((base_5696 / "report" / "LBP_FinnGen").glob("*Gene_Diagnostic_Info.csv")))

# 5699
cauchy_5699 = pd.read_csv(next((base_5699 / "cauchy_combination").glob("*.csv.gz")))
gsmap_5699 = pd.read_csv(next((base_5699 / "report" / "LBP_FinnGen" / "gsMap_plot").glob("*.csv")))
gene_5699 = pd.read_csv(next((base_5699 / "report" / "LBP_FinnGen").glob("*Gene_Diagnostic_Info.csv")))

# ---------- Add labels ----------
cauchy_5696["sample"] = "5696"
cauchy_5699["sample"] = "5699"
cauchy_all = pd.concat([cauchy_5696, cauchy_5699], axis=0)
cauchy_all["neglog10_p"] = -np.log10(cauchy_all["p_cauchy"])

# top diagnostic genes
gene_5696_top = gene_5696.head(10).copy()
gene_5696_top["sample"] = "5696"
gene_5699_top = gene_5699.head(10).copy()
gene_5699_top["sample"] = "5699"
gene_all = pd.concat([gene_5696_top, gene_5699_top], axis=0)

# ---------- Plot ----------
fig, axes = plt.subplots(2, 2, figsize=(14, 12))

# Panel A: 5696 spatial map
sc1 = axes[0, 0].scatter(
    gsmap_5696["sx"], gsmap_5696["sy"],
    c=gsmap_5696["logp"],
    s=8,
    cmap="viridis"
)
axes[0, 0].invert_yaxis()
axes[0, 0].set_title("A. GSM6919906 spatial hotspots")
axes[0, 0].set_xlabel("sx")
axes[0, 0].set_ylabel("sy")
plt.colorbar(sc1, ax=axes[0, 0], label="-log10(P)")

# Panel B: 5699 spatial map
sc2 = axes[0, 1].scatter(
    gsmap_5699["sx"], gsmap_5699["sy"],
    c=gsmap_5699["logp"],
    s=8,
    cmap="viridis"
)
axes[0, 1].invert_yaxis()
axes[0, 1].set_title("B. GSM6919909 spatial hotspots")
axes[0, 1].set_xlabel("sx")
axes[0, 1].set_ylabel("sy")
plt.colorbar(sc2, ax=axes[0, 1], label="-log10(P)")

# Panel C: cauchy comparison
for sample, subdf in cauchy_all.groupby("sample"):
    subdf = subdf.sort_values("neglog10_p", ascending=False)
    axes[1, 0].plot(
        subdf["annotation"].astype(str),
        subdf["neglog10_p"],
        marker="o",
        label=sample
    )
axes[1, 0].set_xlabel("Annotation")
axes[1, 0].set_ylabel("-log10(p_cauchy)")
axes[1, 0].set_title("C. Annotation-level Cauchy comparison")
axes[1, 0].legend()

# Panel D: top diagnostic genes
plot_df = gene_all.sort_values(["sample", "PCC"], ascending=[True, True]).copy()
y_labels = plot_df["sample"] + ":" + plot_df["Gene"]
axes[1, 1].barh(y_labels, plot_df["PCC"])
axes[1, 1].set_xlabel("PCC")
axes[1, 1].set_ylabel("Gene")
axes[1, 1].set_title("D. Top diagnostic genes")

plt.tight_layout()
plt.savefig(outdir / "Figure6_human_spinal_gsmap.png", dpi=300, bbox_inches="tight")
plt.savefig(outdir / "Figure6_human_spinal_gsmap.pdf", bbox_inches="tight")
print("Saved Figure 6 to:", outdir)