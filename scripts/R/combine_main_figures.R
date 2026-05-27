library(png)
library(grid)
library(ggplot2)
library(patchwork)

fig_dir <- "/home/asset/CLBP_brain_eQTL/04_results/06_figures"
out_dir <- "/home/asset/CLBP_brain_eQTL/04_results/06_figures/combined"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

img_plot <- function(path, tag = NULL) {
  img <- readPNG(path)
  g <- rasterGrob(img, interpolate = TRUE)
  p <- ggplot() +
    annotation_custom(g, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    theme_void()
  if (!is.null(tag)) {
    p <- p + plot_annotation(tag_levels = "A")
  }
  p
}

# ---------- Figure 2 ----------
p2a <- img_plot(file.path(fig_dir, "Figure2A_LDSC_summary_refined.png"))
p2b <- img_plot(file.path(fig_dir, "Figure2B_MAGMA_top15_refined.png"))
p2c <- img_plot(file.path(fig_dir, "Figure2C_PoPS_top15_refined.png"))
p2d <- img_plot(file.path(fig_dir, "Figure2D_MAGMA_PoPS_scatter_refined.png"))

fig2_combined <- (p2a | p2b) / (p2c | p2d)

ggsave(
  file.path(out_dir, "Figure2_combined.png"),
  fig2_combined,
  width = 12,
  height = 10,
  dpi = 300
)

# ---------- Figure 3 ----------
p3a <- img_plot(file.path(fig_dir, "Figure3A_MR_tested_counts_refined.png"))
p3b <- img_plot(file.path(fig_dir, "Figure3B_MR_sig_counts_refined.png"))
p3c <- img_plot(file.path(fig_dir, "Figure3C_MR_top_hits_refined.png"))
p3d <- img_plot(file.path(fig_dir, "Figure3D_MR_repeat_gene_heatmap_refined.png"))

fig3_combined <- (p3a | p3b) / (p3c | p3d)

ggsave(
  file.path(out_dir, "Figure3_combined.png"),
  fig3_combined,
  width = 12,
  height = 10,
  dpi = 300
)