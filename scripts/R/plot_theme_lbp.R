library(ggplot2)
library(scales)

cell_pal <- c(
  "Astrocytes" = "#D55E00",
  "Endothelial_cells" = "#56B4E9",
  "Excitatory_Neurons" = "#009E73",
  "Inhibitory_Neurons" = "#0072B2",
  "Microglia" = "#CC79A7",
  "Oligodendrocytes" = "#E69F00",
  "OPCs" = "#009E73AA",
  "Pericytes" = "#7F7F7F"
)

priority_pal <- c(
  "Core" = "#D55E00",
  "Supportive" = "#4C78A8",
  "Lower-priority" = "#BDBDBD"
)

blue_fill <- "#4C78A8"
teal_fill <- "#72B7B2"
orange_fill <- "#F58518"

heat_cols <- c("#F7FBFF", "#C6DBEF", "#6BAED6", "#3182BD", "#08519C")

scale01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (is.na(rng[1]) || is.na(rng[2]) || diff(rng) == 0) return(rep(0.5, length(x)))
  (x - rng[1]) / diff(rng)
}

theme_lbp <- function() {
  theme_bw(base_size = 11) +
    theme(
      panel.grid.major = element_line(color = "#E5E5E5", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(face = "bold", size = 12, hjust = 0),
      legend.title = element_text(face = "bold"),
      legend.background = element_blank(),
      plot.background = element_rect(fill = "white", color = NA)
    )
}