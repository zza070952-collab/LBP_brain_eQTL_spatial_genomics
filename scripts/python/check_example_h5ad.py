import scanpy as sc

h5 = "/home/asset/CLBP_brain_eQTL/00_raw/ref_gsmap/mouse_embryo_E16_example_data/ST/E16.5_E1S1.MOSTA.h5ad"
adata = sc.read_h5ad(h5)

print("shape:", adata.shape)
print("layers:", list(adata.layers.keys()))
print("obsm:", list(adata.obsm.keys()))
print("obs columns:", list(adata.obs.columns))
