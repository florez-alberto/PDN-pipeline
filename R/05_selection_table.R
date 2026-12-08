#!/usr/bin/env Rscript
# ============================================================================
# 05_selection_table.R — selection table of top (or user-supplied) peptides
#                       across all samples, with cluster assignments
#
# Usage:
#   Rscript R/05_selection_table.R [--base DIR] [--samples S1,S2,...]
#          [--hits FILE] [--top 20] [--k 20] [--min-count 5] [--out DIR]
#
#   When --hits <csv> is supplied (columns: sequence[,name,kd]), builds the
#   table for those peptides; otherwise automatically selects the top --top
#   most abundant peptides observed across --samples.
#
# Example:
#   Rscript R/05_selection_table.R --samples mock_sample,demo_A,demo_B
# ============================================================================

.local_dir <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(.local_dir, "common.R"))

suppressPackageStartupMessages({ library(ggplot2); library(stringdist) })

pa <- parse_args(commandArgs(trailingOnly = TRUE))
args <- pa$rest
base <- pa$base

o <- take_opt(args, "--samples", "F_2,F_3,R_2,R_3"); args <- o$rest; samples <- strsplit(o$val, ",")[[1]]
o <- take_opt(args, "--hits", NULL);                   args <- o$rest; hits_file <- o$val
o <- take_opt(args, "--top", "20");                    args <- o$rest; top_n <- as.integer(o$val)
o <- take_opt(args, "--k", "20");                      args <- o$rest; k <- as.integer(o$val)
o <- take_opt(args, "--min-count", "5");               args <- o$rest; min_count <- as.numeric(o$val)
o <- take_opt(args, "--out", NULL);                    args <- o$rest; outdir <- o$val
if (is.null(outdir)) outdir <- ensure_dir(data_dir(base, "05_selection"))

# Determine target peptide list: user-supplied --hits CSV or top abundant across samples
if (!is.null(hits_file)) {
  hits_df <- read_peptide_csv(hits_file)
  target_seqs <- hits_df$sequence
  target_names <- hits_df$name
} else {
  all_counts <- lapply(samples, function(s) {
    cc <- read_count_csv(count_csv(base, s))
    cc$Sequence <- as.character(cc$Sequence)
    cc
  })
  combined <- do.call(rbind, all_counts)
  agg <- aggregate(Count ~ Sequence, data = combined, FUN = sum)
  agg <- agg[!grepl("[*_]", agg$Sequence), ]
  agg <- agg[order(agg$Count, decreasing = TRUE), ]
  agg <- head(agg, top_n)
  if (nrow(agg) == 0) stop("No peptides found across samples.")
  target_seqs <- agg$Sequence
  target_names <- paste0("Seq_", seq_len(nrow(agg)))
}

# hamming clustering of one sample's abundant sequences
cluster_of <- function(sample) {
  data <- read_count_csv(count_csv(base, sample))
  data <- data[data$Count > min_count, ]
  data <- data[order(data$Count, decreasing = TRUE), ]
  if (nrow(data) < 2) {
    df <- data.frame(sequence = data$Sequence, ct = rep(1, nrow(data)), stringsAsFactors = FALSE)
    colnames(df)[2] <- paste0(sample, "Clust")
    return(df)
  }
  d <- stringdistmatrix(data$Sequence, data$Sequence, method = "hamming")
  ct <- cutree_safe(hclust(as.dist(d)), k)
  df <- data.frame(sequence = data$Sequence, ct = ct, stringsAsFactors = FALSE)
  colnames(df)[2] <- paste0(sample, "Clust")
  df
}

# per-sample phenoGeno + count table
data <- data.frame(sequence = target_seqs, names = target_names, stringsAsFactors = FALSE)
for (s in samples) {
  pheno <- read_pheno_csv(pheno_csv(base, s))
  counts <- read_count_csv(count_csv(base, s))
  colnames(counts) <- c("sequence", "count")
  t <- merge(counts, pheno, by = "sequence", all.x = TRUE)
  t <- t[, c("sequence", "number_of_elements_in_the_origin_list", "posible_combinations", "count")]
  colnames(t) <- c("sequence", paste0(s, "n"), paste0(s, "N"), paste0(s, "count"))
  data <- merge(data, t, by = "sequence", all.x = TRUE)
  data <- merge(data, cluster_of(s), by = "sequence", all.x = TRUE)
}

# NA -> "-", preserve target order
data <- data.frame(lapply(data, function(x) ifelse(is.na(x), "-", x)), stringsAsFactors = FALSE)
data <- data[match(target_seqs, data$sequence), ]

pathforimage <- file.path(outdir, "tableSelection.pdf")
save_kable_table(data, pathforimage,
                 col_widths = c("28mm", rep("8mm", ncol(data) - 1)))
