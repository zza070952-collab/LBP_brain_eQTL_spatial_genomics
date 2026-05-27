import pandas as pd
import os

infile = "/home/asset/CLBP_brain_eQTL/00_raw/ref_pops/pops_native.loc"
outfile = "/home/asset/CLBP_brain_eQTL/00_raw/ref_pops/pops_native_for_pops.tsv"

# 先尝试按“有表头”读取
df = pd.read_csv(infile, delim_whitespace=True, dtype=str)

def save_standard(x):
    x = x.copy()
    x["CHR"] = x["CHR"].astype(str).str.replace("^chr", "", regex=True)
    x = x[~x["CHR"].isin(["X","Y","MT","M"])]
    x["TSS"] = pd.to_numeric(x["TSS"], errors="coerce")
    x = x.dropna(subset=["ENSGID", "CHR", "TSS"])
    x["TSS"] = x["TSS"].astype(int)
    x = x[["ENSGID", "CHR", "TSS"]].drop_duplicates()
    x.to_csv(outfile, sep="\t", index=False)
    print("Wrote:", outfile)
    print("Rows:", len(x))
    print(x.head())

cols_upper = {c.upper(): c for c in df.columns}

# 情况1：已经有 ENSGID/CHR/TSS
if all(k in cols_upper for k in ["ENSGID", "CHR", "TSS"]):
    x = df.rename(columns={
        cols_upper["ENSGID"]: "ENSGID",
        cols_upper["CHR"]: "CHR",
        cols_upper["TSS"]: "TSS",
    })
    save_standard(x)

# 情况2：有表头，但类似 GENE/CHR/START/STOP
elif all(k in cols_upper for k in ["CHR"]) and ("GENE" in cols_upper or "ENSG" in cols_upper) and ("START" in cols_upper or "BPSTART" in cols_upper):
    gene_col = cols_upper["GENE"] if "GENE" in cols_upper else cols_upper["ENSG"]
    start_col = cols_upper["START"] if "START" in cols_upper else cols_upper["BPSTART"]
    x = pd.DataFrame({
        "ENSGID": df[gene_col],
        "CHR": df[cols_upper["CHR"]],
        "TSS": df[start_col]
    })
    save_standard(x)

# 情况3：其实是无表头，重新按无表头读
else:
    df2 = pd.read_csv(infile, delim_whitespace=True, header=None, dtype=str)
    if df2.shape[1] < 3:
        raise ValueError("pops_native.loc 列数太少，无法构造 ENSGID/CHR/TSS")

    # 常见无表头格式：ENSGID CHR START STOP ...
    x = pd.DataFrame({
        "ENSGID": df2.iloc[:, 0],
        "CHR": df2.iloc[:, 1],
        "TSS": df2.iloc[:, 2]
    })
    save_standard(x)
