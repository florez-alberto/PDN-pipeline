#!/usr/bin/env Rscript
# ============================================================================
# 07_clustering.R — Hamming-distance clustering of a sample's abundant
#                  sequences, circular dendrogram + cluster table
#
# Usage:
#   Rscript R/07_clustering.R [--base DIR] [--k 20] [--min-count 5]
#                             [--top 10] [--hits FILE] [--kd] [--out DIR] <sample>
#
#   Takes outputs/03_counts/<sample>_count_protein.csv, keeps sequences with
#   count > --min-count, clusters them by Hamming distance (k = --k), and writes:
#     <sample>_circular_dendrogram.svg
#     <sample>_tree_rect.svg
#     <sample>_clusters.csv
#   When --hits <csv> is provided, highlights those named peptides (with KD if
#   --kd); otherwise highlights the top --top most abundant sequences.
#
# Example:
#   Rscript R/07_clustering.R --min-count 5 demo_A
# ============================================================================

.local_dir <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(.local_dir, "common.R"))

suppressPackageStartupMessages({ library(ggplot2); library(stringdist); library(ape); library(ggtree) })

pa <- parse_args(commandArgs(trailingOnly = TRUE))
args <- pa$rest
base <- pa$base

o <- take_opt(args, "--k", "20");         args <- o$rest; k <- as.integer(o$val)
o <- take_opt(args, "--min-count", "10"); args <- o$rest; min_count <- as.numeric(o$val)
o <- take_opt(args, "--top", "10");       args <- o$rest; top_n <- as.integer(o$val)
o <- take_opt(args, "--hits", NULL);      args <- o$rest; hits_file <- o$val
o <- take_flag(args, "--kd");             args <- o$rest; use_kd <- o$val
o <- take_opt(args, "--out", NULL);       args <- o$rest; fig_outdir <- o$val
tab_outdir <- ensure_dir(data_dir(base, "05_selection"))
if (is.null(fig_outdir)) fig_outdir <- ensure_dir(fig_dir(base, "03_selection_and_clustering"))

if (length(args) != 1) stop("Pass exactly one sample, e.g.: Rscript R/07_clustering.R demo_A")
sample <- args[1]

# 1. filter and sort
data <- read_count_csv(count_csv(base, sample))
data <- data[data$Count > min_count, ]
data <- data[order(data$Count, decreasing = TRUE), ]
if (nrow(data) < 2) stop("Fewer than 2 sequences with count > ", min_count)

# 2-3. distance matrix with stable tip ids
d <- stringdistmatrix(data$Sequence, data$Sequence, method = "hamming")
tip_ids <- paste0("seq_", seq_len(nrow(data)))
rownames(d) <- tip_ids
colnames(d) <- tip_ids

# 4. display labels: matched --hits CSV entries, or top-N abundant sequences
display_labels <- rep("", nrow(data))
if (!is.null(hits_file)) {
  hits_df <- read_peptide_csv(hits_file)
  matched_idx <- match(data$Sequence, hits_df$sequence)
  selected <- which(!is.na(matched_idx))
  for (i in selected) {
    nm <- hits_df$name[matched_idx[i]]
    kd <- hits_df$kd[matched_idx[i]]
    lab <- if (use_kd && !is.na(kd)) paste0(nm, " (", kd, "): ", data$Count[i]) else paste0(nm, ": ", data$Count[i])
    display_labels[i] <- lab
  }
  label_names <- hits_df$name[matched_idx[selected]]
} else {
  selected <- seq_len(min(top_n, nrow(data)))
  display_labels[selected] <- paste0("#", selected, " (", data$Count[selected], ")")
  label_names <- data$Sequence[selected]
}

# 5-6. clustering
hc <- hclust(as.dist(d))
dt <- as.phylo(hc)
ct <- cutree_safe(hc, k)
k <- length(unique(ct))

cat("=== CLUSTER ASSIGNMENTS FOR HIGHLIGHTED PEPTIDES ===\n")
if (length(selected) > 0) {
  for (idx in seq_along(selected)) {
    i <- selected[idx]
    cat(sprintf("%s (count: %d), cluster %d\n", label_names[idx], data$Count[i], ct[i]))
  }
} else {
  cat("No matching peptides found.\n")
}
cat("\n=== SEQUENCE COUNT PER CLUSTER ===\n")
print(table(ct))

# cluster table: top 10 per cluster when the cluster has more than 10 members
ct_data <- data.frame(Sequence = data$Sequence, Count = data$Count, ct = ct)
ct_data <- ct_data[order(ct_data$ct, ct_data$Count, decreasing = TRUE), ]
extract_final <- data.frame()
for (i in seq_len(k)) {
  sub <- ct_data[ct_data$ct == i, ]
  if (nrow(sub) == 0) next
  extract_final <- rbind(extract_final, if (nrow(sub) > 10) head(sub, 10) else sub)
}
csv_file <- file.path(tab_outdir, paste0(sample, "_clusters.csv"))
write.csv(extract_final, csv_file, row.names = FALSE)
cat("Wrote", csv_file, "\n")

# 7-10. circular dendrogram with cluster bands
group_info <- split(tip_ids, ct)
dt_grouped <- groupOTU(dt, group_info)

branch_colors <- c("0" = "gray45", setNames(publication_palette, as.character(seq_len(k))))
fill_colors   <- setNames(publication_palette, as.character(seq_len(k)))

meta_df <- data.frame(label = tip_ids, cluster = factor(ct), display = display_labels,
                      stringsAsFactors = FALSE)

p_base <- ggtree(dt_grouped, layout = "circular", aes(color = group), size = 0.55) %<+% meta_df
tree_data <- p_base$data
tip_data  <- tree_data[tree_data$isTip, ]
r_max     <- max(tree_data$x, na.rm = TRUE)
r_inner   <- r_max * 0.60
r_outer   <- r_max * 1.05

band_list <- list(); arc_list <- list()
for (i in seq_len(k)) {
  c_tips <- tip_ids[ct == i]
  y_pos  <- tip_data$y[tip_data$label %in% c_tips]
  if (length(y_pos) > 0) {
    y_min <- min(y_pos) - 0.45
    y_max <- max(y_pos) + 0.45
    band_list[[length(band_list) + 1]] <- data.frame(cluster = as.character(i),
      xmin = r_inner, xmax = r_outer, ymin = y_min, ymax = y_max)
    arc_list[[length(arc_list) + 1]] <- data.frame(cluster = as.character(i),
      x = r_outer, y = seq(y_min, y_max, length.out = 40))
  }
}
band_df <- do.call(rbind, band_list)
arc_df  <- do.call(rbind, arc_list)

p_final <- p_base +
  geom_rect(data = band_df,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = cluster),
            inherit.aes = FALSE, alpha = 0.22, color = NA) +
  geom_path(data = arc_df,
            aes(x = x, y = y, group = cluster, color = cluster),
            inherit.aes = FALSE, linewidth = 1.8, lineend = "round") +
  geom_tree(size = 0.6) +
  geom_tiplab(aes(label = display, color = group), size = 2.4, fontface = "bold",
              offset = r_max * 0.07, align = FALSE) +
  scale_color_manual(values = branch_colors, guide = "none") +
  scale_fill_manual(values = fill_colors, guide = "none") +
  theme_void() +
  theme(legend.position = "none")

suppressPackageStartupMessages(library(svglite))
svg_file <- file.path(fig_outdir, paste0(sample, "_circular_dendrogram.svg"))
ggsave(svg_file, plot = p_final, device = "svg", width = 10, height = 10, units = "in")
cat("Wrote", svg_file, "\n")

p_rect <- ggtree(hc, layout = "rectangular", size = 0.7) %<+% meta_df +
  geom_tiplab(aes(label = display), size = 3, fontface = "bold") +
  theme_tree(legend.position = "none")
rect_file <- file.path(fig_outdir, paste0(sample, "_tree_rect.svg"))
ggsave(rect_file, plot = p_rect, device = "svg", width = 10, height = 8, units = "in")
cat("Wrote", rect_file, "\n")
