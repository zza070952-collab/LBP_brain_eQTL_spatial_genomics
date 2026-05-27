from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind

# =========================
# Paths
# =========================
# 改成你的实际文件名即可
excel_path = Path("/home/asset/CLBP_brain_eQTL/09_qpcr/Figure7_qPCR_raw.xls")
outdir = Path("/home/asset/CLBP_brain_eQTL/06_figures")
outdir.mkdir(parents=True, exist_ok=True)

# =========================
# Config
# =========================
GENES = ["GMPPB", "QPRT", "DPYSL5", "LGI4"]

MODEL_LABELS = {
    "SH": "A. Neuronal-like model (RA-differentiated SH-SY5Y)",
    "U": "B. Astroglial-like model (U251)",
}

# 保持和 fig2-fig6 相近的主流蓝/橙风格
CONTROL_COLOR = "#1f77b4"   # matplotlib tab:blue
STIM_COLOR = "#ff7f0e"      # matplotlib tab:orange

POINT_COLORS_CTRL = ["#2ca02c", "#9467bd", "#d62728"]
POINT_COLORS_STIM = ["#8c564b", "#7f7f7f", "#17becf"]

# 全局风格
plt.rcParams.update({
    "font.size": 11,
    "axes.titlesize": 13,
    "axes.labelsize": 11,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "legend.fontsize": 10,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})

# =========================
# Helpers
# =========================
def clean_columns(df):
    new_cols = []
    for c in df.columns:
        c = str(c).replace("\n", " ").replace("−", "-").replace("Δ", "Delta").strip()
        c = " ".join(c.split())
        new_cols.append(c)
    df.columns = new_cols
    return df

def find_col(df, keywords):
    for col in df.columns:
        low = col.lower()
        if all(k.lower() in low for k in keywords):
            return col
    raise KeyError(f"Cannot find column for keywords {keywords}. Columns: {df.columns.tolist()}")

def significance_label(p):
    if pd.isna(p):
        return "NA"
    if p < 0.0001:
        return "****"
    elif p < 0.001:
        return "***"
    elif p < 0.01:
        return "**"
    elif p < 0.05:
        return "*"
    else:
        return "ns"

def read_excel_auto(path, sheet_name):
    # 自动兼容 xls / xlsx
    suffix = path.suffix.lower()
    if suffix == ".xlsx":
        return pd.read_excel(path, sheet_name=sheet_name, engine="openpyxl")
    elif suffix == ".xls":
        return pd.read_excel(path, sheet_name=sheet_name, engine="xlrd")
    else:
        return pd.read_excel(path, sheet_name=sheet_name)

def prepare_sheet(df):
    df = clean_columns(df.copy())

    col_sample = find_col(df, ["sample"])
    col_cond = find_col(df, ["condition"])
    col_rep = find_col(df, ["biol"])
    col_gene = find_col(df, ["gene"])
    col_dct = find_col(df, ["deltact"])
    col_rel = find_col(df, ["relative", "expression"])

    out = df[[col_sample, col_cond, col_rep, col_gene, col_dct, col_rel]].copy()
    out.columns = ["sample_id", "condition", "biol_rep", "gene", "delta_ct", "relative_expression"]

    out["condition"] = out["condition"].astype(str).str.strip()
    out["gene"] = out["gene"].astype(str).str.strip()
    out["biol_rep"] = out["biol_rep"].astype(str).str.strip()

    # 只保留目标基因
    out = out[out["gene"].isin(GENES)].copy()

    out["delta_ct"] = pd.to_numeric(out["delta_ct"], errors="coerce")
    out["relative_expression"] = pd.to_numeric(out["relative_expression"], errors="coerce")
    out = out.dropna(subset=["delta_ct", "relative_expression"])

    # 统一 condition 标签
    out["condition"] = out["condition"].replace({
        "Stimulated": "Stimulated",
        "Stimulate d": "Stimulated",
        "Stimulate": "Stimulated",
        "Control": "Control"
    })

    return out

def summarize_model(df_model):
    summary_rows = []
    stat_rows = []

    for gene in GENES:
        sub = df_model[df_model["gene"] == gene].copy()
        ctrl = sub[sub["condition"] == "Control"]
        stim = sub[sub["condition"] == "Stimulated"]

        for cond_name, group_df in [("Control", ctrl), ("Stimulated", stim)]:
            summary_rows.append({
                "gene": gene,
                "condition": cond_name,
                "mean_rel": group_df["relative_expression"].mean(),
                "sd_rel": group_df["relative_expression"].std(ddof=1),
                "n": group_df.shape[0]
            })

        # 统计用 ΔCt
        if ctrl.shape[0] >= 2 and stim.shape[0] >= 2:
            pval = ttest_ind(ctrl["delta_ct"], stim["delta_ct"], equal_var=False).pvalue
        else:
            pval = np.nan

        stat_rows.append({
            "gene": gene,
            "p_delta_ct": pval,
            "sig_label": significance_label(pval)
        })

    return pd.DataFrame(summary_rows), pd.DataFrame(stat_rows)

def draw_panel(ax, df_model, summary_df, stats_df, title):
    x = np.arange(len(GENES))
    width = 0.34

    ctrl_summary = summary_df[summary_df["condition"] == "Control"].set_index("gene").loc[GENES]
    stim_summary = summary_df[summary_df["condition"] == "Stimulated"].set_index("gene").loc[GENES]
    stats_df = stats_df.set_index("gene").loc[GENES]

    # 柱子
    ax.bar(
        x - width/2,
        ctrl_summary["mean_rel"].values,
        width=width,
        color=CONTROL_COLOR,
        yerr=ctrl_summary["sd_rel"].fillna(0).values,
        capsize=4,
        label="Control",
        alpha=0.88,
        linewidth=0
    )

    ax.bar(
        x + width/2,
        stim_summary["mean_rel"].values,
        width=width,
        color=STIM_COLOR,
        yerr=stim_summary["sd_rel"].fillna(0).values,
        capsize=4,
        label="Stimulated",
        alpha=0.88,
        linewidth=0
    )

    # 散点
    rng = np.random.default_rng(2026)
    for i, gene in enumerate(GENES):
        ctrl_vals = df_model[(df_model["gene"] == gene) & (df_model["condition"] == "Control")]["relative_expression"].values
        stim_vals = df_model[(df_model["gene"] == gene) & (df_model["condition"] == "Stimulated")]["relative_expression"].values

        ctrl_jitter = rng.normal(0, 0.025, size=len(ctrl_vals))
        stim_jitter = rng.normal(0, 0.025, size=len(stim_vals))

        for j, y in enumerate(ctrl_vals):
            ax.scatter(
                i - width/2 + ctrl_jitter[j],
                y,
                s=34,
                color=POINT_COLORS_CTRL[j % len(POINT_COLORS_CTRL)],
                zorder=3,
                edgecolor="none"
            )

        for j, y in enumerate(stim_vals):
            ax.scatter(
                i + width/2 + stim_jitter[j],
                y,
                s=34,
                color=POINT_COLORS_STIM[j % len(POINT_COLORS_STIM)],
                zorder=3,
                edgecolor="none"
            )

        # 显著性括号
        ymax = max(
            ctrl_summary.loc[gene, "mean_rel"] + (0 if pd.isna(ctrl_summary.loc[gene, "sd_rel"]) else ctrl_summary.loc[gene, "sd_rel"]),
            stim_summary.loc[gene, "mean_rel"] + (0 if pd.isna(stim_summary.loc[gene, "sd_rel"]) else stim_summary.loc[gene, "sd_rel"]),
        )
        y = ymax + 0.22
        h = 0.04
        ax.plot([i - width/2, i - width/2, i + width/2, i + width/2],
                [y, y+h, y+h, y],
                color="black", linewidth=1)
        ax.text(i, y+h+0.03, stats_df.loc[gene, "sig_label"], ha="center", va="bottom", fontsize=11)

    # 坐标和样式
    ax.set_xticks(x)
    ax.set_xticklabels([rf"$\it{{{g}}}$" for g in GENES])
    ax.set_ylabel(r"Relative expression (2$^{-\Delta\Delta Ct}$)")
    ax.set_title(title, pad=12)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1)
    ax.spines["bottom"].set_linewidth(1)
    ax.tick_params(width=1)
    ax.set_ylim(bottom=0)

def main():
    sh_raw = read_excel_auto(excel_path, sheet_name="SH")
    u_raw = read_excel_auto(excel_path, sheet_name="U")

    sh = prepare_sheet(sh_raw)
    u = prepare_sheet(u_raw)

    sh_summary, sh_stats = summarize_model(sh)
    u_summary, u_stats = summarize_model(u)

    # 输出统计表
    stats_out = pd.concat([
        sh_stats.assign(model="SH-SY5Y"),
        u_stats.assign(model="U251")
    ], ignore_index=True)
    stats_out_path = outdir / "Figure7_main_qPCR_stats_summary.csv"
    stats_out.to_csv(stats_out_path, index=False)

    # 作图：正文主图版，仅 2 panels
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), constrained_layout=True)

    draw_panel(
        axes[0],
        sh,
        sh_summary,
        sh_stats,
        MODEL_LABELS["SH"]
    )
    draw_panel(
        axes[1],
        u,
        u_summary,
        u_stats,
        MODEL_LABELS["U"]
    )

    # 统一图例
    handles, labels = axes[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.05))

    png_path = outdir / "Figure7_main_qPCR.png"
    pdf_path = outdir / "Figure7_main_qPCR.pdf"

    plt.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.savefig(pdf_path, bbox_inches="tight")
    print("Saved:")
    print(png_path)
    print(pdf_path)
    print(stats_out_path)

if __name__ == "__main__":
    main()