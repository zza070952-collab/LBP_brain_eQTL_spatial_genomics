library(data.table)
library(dplyr)
library(stringr)
library(ggplot2)

cell_pal <- c(
  "Astrocytes" = "#D55E00",
  "Endothelial_cells" = "#56B4E9",
  "Excitatory_Neurons" = "#009E73",
  "Inhibitory_Neurons" = "#0072B2",
  "Microglia" = "#CC79A7",
  "Oligodendrocytes" = "#E69F00",
  "OPCs" = "#4DB6A3",
  "Pericytes" = "#8C8C8C"
)

priority_pal <- c(
  "Core" = "#D55E00",
  "Supportive" = "#4C78A8",
  "Lower-priority" = "#B3B3B3"
)

blue_fill <- "#4C78A8"
teal_fill <- "#59AFA0"
orange_fill <- "#E17C05"

heat_cols <- c("#F7FBFF", "#DEEBF7", "#9ECAE1", "#4292C6", "#08519C")

theme_lbp <- function() {
  theme_bw(base_size = 11) +
    theme(
      panel.grid.major = element_line(color = "#E6E6E6", linewidth = 0.35),
      panel.grid.minor = element_blank(),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(face = "bold", size = 12, hjust = 0),
      legend.title = element_text(face = "bold"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

scale01 <- function(x) {
  x <- as.numeric(x)
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  rng <- range(x, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2])) return(rep(NA_real_, length(x)))
  if ((rng[2] - rng[1]) == 0) return(rep(1, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

read_symbol_map <- function(path) {
  dt <- fread(path, sep = "\t", header = FALSE, fill = TRUE, quote = "", data.table = FALSE)

  if (ncol(dt) < 2) stop("Mapping file must have at least 2 columns.")

  ensg <- sub("\\..*$", "", as.character(dt[[1]]))
  raw2 <- as.character(dt[[2]])

  # 情况1：第二列本来就是 gene symbol
  sym <- raw2

  # 情况2：第二列是 gencode attribute 串，里面包含 gene_name "XXX"
  has_gene_name <- grepl('gene_name "', raw2)
  sym[has_gene_name] <- sub('.*gene_name "([^"]+)".*', '\\1', raw2[has_gene_name])

  # 情况3：第二列像  TCF4"; level 1; hgnc_id ...
  no_gene_name <- !has_gene_name
  sym[no_gene_name] <- sub('^"?([^";]+).*', '\\1', raw2[no_gene_name])

  sym <- gsub('"', "", sym)
  sym <- trimws(sym)
  sym <- sub(";.*$", "", sym)

  out <- data.frame(
    ENSGID = ensg,
    gene_symbol = sym,
    stringsAsFactors = FALSE
  )

  out <- out %>%
    filter(!is.na(ENSGID), ENSGID != "", !is.na(gene_symbol), gene_symbol != "") %>%
    distinct(ENSGID, .keep_all = TRUE)

  out
}

extract_main_se <- function(lines, pattern) {
  x <- grep(pattern, lines, value = TRUE)
  if (length(x) == 0) return(c(value = NA_real_, se = NA_real_))
  m <- str_match(x[1], "([-0-9.eE]+) \\(([-0-9.eE]+)\\)")
  c(value = as.numeric(m[,2]), se = as.numeric(m[,3]))
}

extract_eq_value <- function(lines, pattern) {
  x <- grep(pattern, lines, value = TRUE)
  if (length(x) == 0) return(NA_real_)

  # 优先抓 = 后面的数
  m <- str_match(x[1], "=\\s*([-0-9.eE]+)")
  if (!is.na(m[,2])) return(as.numeric(m[,2]))

  # 兜底：抓最后一个数字
  m2 <- str_match(x[1], "([-0-9.eE]+)\\s*$")
  as.numeric(m2[,2])
}

parse_ldsc_metrics <- function(baseline_log, hm3_log) {
  base_lines <- readLines(baseline_log, warn = FALSE)
  hm3_lines  <- readLines(hm3_log, warn = FALSE)

  obs_res <- extract_main_se(base_lines, "Total Observed scale h2")
  int_res <- extract_main_se(base_lines, "^Intercept:")
  rat_res <- extract_main_se(base_lines, "^Ratio")

  lambda_val  <- extract_eq_value(hm3_lines, "Lambda GC")
  meanchi_val <- extract_eq_value(hm3_lines, "Mean chi\\^2|Mean Chi\\^2")

  data.frame(
    metric = c("Observed h2", "Intercept", "Ratio", "Lambda GC", "Mean chi-square"),
    value  = c(obs_res["value"], int_res["value"], rat_res["value"], lambda_val, meanchi_val),
    se     = c(obs_res["se"], int_res["se"], rat_res["se"], NA, NA),
    stringsAsFactors = FALSE
  )
}

is_mhc_gene <- function(gene_symbol) {
  grepl("^HLA-|^BTNL2$|^ZSCAN31$|^MICB$|^TRIM40$|^HCG27$|^MUC21$|^MUC22$|^MUC20$|^C4A$|^C4B$", gene_symbol)
}