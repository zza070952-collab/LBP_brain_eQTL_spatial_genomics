import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

base = Path("/home/asset/CLBP_brain_eQTL/04_results/08_gsmap/01_main/E16.5_E1S1_MOSTA")
outdir = Path("/home/asset/CLBP_brain_eQTL/06_figures")
outdir.mkdir(parents=True, exist_ok=True)

# ---------- Input files ----------
cauchy_file = base / "cauchy_combination" / "E16.5_E1S1_MOSTA_LBP_FinnGen.Cauchy.csv.gz"
gsmap_file = base / "report" / "LBP_FinnGen" / "gsMap_plot" / "E16.5_E1S1_MOSTA_LBP_FinnGen_gsMap_plot.csv"
gene_file = base / "report" / "LBP_FinnGen" / "E16.5_E1S1_MOSTA_LBP_FinnGen_Gene_Diagnostic_Info.csv"

# ---------- Read data ----------
cauchy = pd.read_csv(cauchy_file)
gsmap = pd.read_csv(gsmap_file)
gene = pd.read_csv(gene_file)

# ---------- Prepare data ----------
cauchy["neglog10_p"] = -np.log10(cauchy["p_cauchy"])
cauchy_plot = cauchy.sort_values("neglog10_p", ascending=True)

top_gene = gene.head(15).copy()
top_gene = top_gene.sort_values("PCC", ascending=True)

# ---------- Plot ----------
fig, axes = plt.subplots(1, 3, figsize=(18, 6))

# Panel A: Cauchy barplot
axes[0].barh(cauchy_plot["annotation"], cauchy_plot["neglog10_p"])
axes[0].set_xlabel("-log10(p_cauchy)")
axes[0].set_ylabel("Annotation")
axes[0].set_title("A. Organ-level Cauchy enrichment")

# Panel B: spatial hotspot map
sc = axes[1].scatter(
    gsmap["sx"], gsmap["sy"],
    c=gsmap["logp"],
    s=6,
    cmap="viridis"
)
axes[1].invert_yaxis()
axes[1].set_xlabel("sx")
axes[1].set_ylabel("sy")
axes[1].set_title("B. Spatial gsMap hotspots")
cbar = plt.colorbar(sc, ax=axes[1])
cbar.set_label("-log10(P)")

# Panel C: top diagnostic genes
axes[2].barh(top_gene["Gene"], top_gene["PCC"])
axes[2].set_xlabel("PCC")
axes[2].set_ylabel("Gene")
axes[2].set_title("C. Top gene diagnostic signals")

plt.tight_layout()
plt.savefig(outdir / "Figure5_mouse_embryo_gsmap.png", dpi=300, bbox_inches="tight")
plt.savefig(outdir / "Figure5_mouse_embryo_gsmap.pdf", bbox_inches="tight")
print("Saved Figure 5 to:", outdir)