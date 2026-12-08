#!/usr/bin/env Rscript
# ============================================================================
# 02_cumsum_plot.R — cumulative abundance plot, position heatmap, MSA & logo
#                    of the top sequences
#
# Usage:
#   Rscript R/02_cumsum_plot.R [--base DIR] [--min-count 5] [--pct 1] <sample>
#
#   <sample> is a sample name (resolved to
#   <base>/outputs/03_counts/<sample>_count_protein.csv) or a full CSV path.
#   Writes SVG figures to figures/01_abundance/:
#     <sample>_cumsum.svg    stacked cumulative-abundance bar
#     <sample>_heatmap.svg   amino-acid abundance per position
#     <sample>_msa.svg       MSA of the individually-abundant (>pct%) sequences
#     <sample>_seqlogo.svg   sequence logo of the same
#
# Example:
#   Rscript R/02_cumsum_plot.R F_3
# ============================================================================

.local_dir <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(.local_dir, "common.R"))

suppressPackageStartupMessages({
  library(ggplot2); library(reshape2); library(scales)
  library(gridExtra); library(cowplot)
})

pa <- parse_args(commandArgs(trailingOnly = TRUE))
args <- pa$rest
base <- pa$base

o <- take_opt(args, "--min-count", "5");  args <- o$rest; min_count <- as.numeric(o$val)
o <- take_opt(args, "--pct", "1");        args <- o$rest; pct_thr   <- as.numeric(o$val)

if (length(args) != 1) stop("Pass exactly one sample, e.g.: Rscript R/02_cumsum_plot.R F_3")
sample <- args[1]

f <- count_csv(base, sample)
outdir <- ensure_dir(fig_dir(base, "01_abundance"))
tag <- tools::file_path_sans_ext(basename(f))          # e.g. F_3_count_protein
tag <- sub("_count_protein$", "", tag)                 # e.g. F_3

df <- read_count_csv(f)
colnames(df) <- c("Sequence", "counts")
df$Percentage <- df$counts / sum(df$counts) * 100
df <- df[order(df$counts, decreasing = TRUE), ]
df <- df[df$counts > min_count, ]
if (nrow(df) == 0) stop("No sequences with count > ", min_count, " in ", f)

# ---- grouping: sequences above --pct each get their own group, the rest are
# ---- binned into 0.5-1%, 0.1-0.5%, <0.1%
bin_of <- function(p) ifelse(p > 1, NA_character_,
                      ifelse(p > 0.5, "0.5-1%",
                      ifelse(p > 0.1, "0.1-0.5%", "<0.1%")))
df$grouping <- ifelse(df$Percentage > pct_thr,
                      paste0(round(df$Percentage, 2), "%"),
                      bin_of(df$Percentage))
df$Unique <- 1
for (b in c("0.5-1%", "0.1-0.5%", "<0.1%")) {
  idx <- which(df$grouping == b)
  if (length(idx) > 0) df$Unique[idx] <- length(idx)
}

bin_levels <- c("<0.1%", "0.1-0.5%", "0.5-1%")
ind_levels <- rev(unique(df$grouping[df$Percentage > pct_thr]))  # df is pct-desc -> ascending
levels_all <- c(intersect(bin_levels, unique(df$grouping)), ind_levels)
df$grouping <- ordered(df$grouping, levels = levels_all)
df$dummy <- "1"
df$Sequence <- as.character(df$Sequence)

# ---- cumulative positions / labels (bar stack follows factor level order) ----
agg_pct <- aggregate(Percentage ~ grouping, df, sum)          # level order
agg_log <- aggregate(log1p(Percentage) ~ grouping, df, sum)    # level order
agg_uni <- aggregate(Unique ~ grouping, df, max)               # level order

valores <- c(0, cumsum(rev(agg_log[, 2])))
nombres <- c("0%", paste0(round(cumsum(rev(agg_pct[, 2])), 2), "%"))
sec_nombres <- as.character(cumsum(c(0, rev(agg_uni[, 2]))))
valores2 <- valores[-length(valores)] + diff(valores) / 2

# labels run top-to-bottom, i.e. in rev(levels) order, aligned with valores2
grp_rev <- rev(levels_all)
group_names <- grp_rev
sequence_names <- sapply(grp_rev, function(g) {
  sub <- df[df$grouping == g, ]
  if (nrow(sub) == 1) paste0(sub$Sequence, " (", sub$counts, ")")
  else paste0(nrow(sub), " unique sequences (", sum(sub$counts), ")")
})
fill_cols <- setNames(rep(c("black", "white"), length.out = length(levels_all)), levels_all)
text_cols <- ifelse(fill_cols[grp_rev] == "black", "white", "black")

df$Percentage <- log1p(df$Percentage)

make_plot <- function(y_labels) {
  ggplot(data = df, aes(dummy, Percentage, group = grouping)) +
    geom_bar(stat = "summary", fun.y = "sum", aes(color = dummy), color = "black", width = 0.04035) +
    geom_bar(aes(fill = grouping), stat = "identity", width = 0.04) +
    ylab("Number of unique sequences") +
    annotate("text", x = 1,   y = valores2, label = group_names,    color = text_cols) +
    annotate("text", x = 1.1, y = valores2, label = sequence_names, color = "black") +
    scale_y_continuous(breaks = valores, labels = y_labels, trans = "reverse") +
    scale_x_discrete(expand = expand_scale(mult = 0.2, add = 0.03), breaks = NULL) +
    scale_fill_manual(values = fill_cols) +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.line.y = element_line(linetype = "solid"),
          legend.position = "none",
          panel.background = element_rect(fill = "white", colour = "white"))
}

p_leg <- make_plot(nombres) + theme(legend.position = "right")
legend <- cowplot::get_legend(p_leg)
p_final <- gridExtra::arrangeGrob(legend, make_plot(sec_nombres), ncol = 2, widths = c(1, 4))

svg_file <- file.path(outdir, paste0(tag, "_cumsum.svg"))
ggsave(svg_file, plot = p_final, width = 10, height = 10, units = "in", dpi = 300)
cat("Wrote", svg_file, "\n")

# ---- amino-acid abundance heatmap per position --------------------------------
split_df <- do.call(rbind, lapply(seq_len(nrow(df)), function(i) {
  s <- df$Sequence[i]
  if (nchar(s) == 15 && !grepl("\n", s)) c(strsplit(s, "")[[1]], as.character(df$counts[i]))
}))
if (!is.null(split_df) && nrow(split_df) > 0) {
  colnames(split_df) <- c(1:15, "counts")
  split_df <- as.data.frame(split_df, stringsAsFactors = FALSE)
  split_df$counts <- as.numeric(split_df$counts)
  long <- melt(split_df, "counts")
  colnames(long) <- c("counts", "position", "aminoacid")
  long$position <- as.numeric(as.character(long$position))

  hm_summary <- dcast(long, aminoacid ~ position, sum, value.var = "counts")
  hm_final <- as.matrix(hm_summary[, -1])
  rownames(hm_final) <- hm_summary$aminoacid
  hm_final <- apply(hm_final, MARGIN = 2, FUN = function(X) X / sum(X) * 100)

  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(ggsci); library(svglite) })
  mypal <- pal_npg("nrc", alpha = 0.7)(3)
  mypal[3] <- "#FFFFFFB2"
  col_fun <- colorRamp2(c(0, 50, 100), rev(mypal))
  hm <- Heatmap(hm_final,
                name = "Abundance (%)",
                column_title = "Position", row_title = "Aminoacid",
                col = col_fun,
                row_names_gp = gpar(fontsize = 17),
                column_names_gp = gpar(fontsize = 17),
                cluster_rows = FALSE, cluster_columns = FALSE,
                rect_gp = gpar(col = "black", lwd = 1),
                cell_fun = function(j, i, x, y, width, height, fill) {
                  if (hm_final[i, j] >= 0.1)
                    grid.text(sprintf("%.1f", hm_final[i, j]), x, y, gp = gpar(fontsize = 15))
                }, column_names_rot = 0)
  hm_file <- file.path(outdir, paste0(tag, "_heatmap.svg"))
  svglite::svglite(hm_file, width = 10, height = 8); draw(hm); dev.off()
  cat("Wrote", hm_file, "\n")
}

# ---- MSA + logo of the individually abundant sequences ------------------------
top <- df[df$Unique == 1, ]
if (nrow(top) >= 2) {
  msa_file   <- file.path(outdir, paste0(tag, "_msa.svg"))
  logo_file  <- file.path(outdir, paste0(tag, "_seqlogo.svg"))
  save_msa(top$Sequence, gsub("%", "", top$grouping), msa_file)
  save_seqlogo(top$Sequence, logo_file)
  cat("Wrote", msa_file, "and", logo_file, "\n")
} else {
  cat("Fewer than 2 individually abundant sequences, skipping MSA/logo.\n")
}
