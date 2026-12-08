#!/usr/bin/env Rscript
# ============================================================================
# 01_count_summary.R — frequency summary of unique protein sequences
#
# Usage:
#   Rscript R/01_count_summary.R [--base DIR] [--min-count 5] <sample> [<sample> ...]
#
#   <sample> is a sample name (resolved to
#   <base>/outputs/03_counts/<sample>_count_protein.csv) or a full CSV path.
#
# Example:
#   Rscript R/01_count_summary.R F_3 R_3
# ============================================================================

.local_dir <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(.local_dir, "common.R"))

pa <- parse_args(commandArgs(trailingOnly = TRUE))
args <- pa$rest
base <- pa$base

o <- take_opt(args, "--min-count", "5"); args <- o$rest; min_count <- as.numeric(o$val)

if (length(args) < 1) stop("Pass at least one sample, e.g.: Rscript R/01_count_summary.R F_3 R_3")

for (sample in args) {
  f <- count_csv(base, sample)
  cat("............................................................\n")
  cat("File:", basename(f), "\n")

  df <- read_count_csv(f)
  total_uniques <- nrow(df)
  total_reads   <- sum(df$Count)

  n_sup5  <- sum(df$Count > min_count)
  n_sup10 <- sum(df$Count > 10)

  cat("Total number of reads:", total_reads, "\n")
  cat("Number of unique protein sequences:", total_uniques, "\n")
  cat(sprintf("Unique sequences with count > %g: %d (%.2f%% of uniques, %.2f%% of reads)\n",
              min_count, n_sup5, 100 * n_sup5 / total_uniques,
              100 * sum(df$Count[df$Count > min_count]) / total_reads))
  cat(sprintf("Unique sequences with count > 10: %d (%.2f%% of uniques, %.2f%% of reads)\n",
              n_sup10, 100 * n_sup10 / total_uniques,
              100 * sum(df$Count[df$Count > 10]) / total_reads))

  # binned distribution to see where the threshold lies
  bins <- data.frame(
    Bin = c("1-5", "6-10", "11-20", "21-50", "51-100", ">100"),
    Lower = c(1, 6, 11, 21, 51, 101),
    Upper = c(5, 10, 20, 50, 100, Inf)
  )
  bins$N_uniques <- mapply(function(lo, hi) sum(df$Count >= lo & df$Count <= hi), bins$Lower, bins$Upper)
  bins$Pct_reads <- mapply(function(lo, hi) 100 * sum(df$Count[df$Count >= lo & df$Count <= hi]) / total_reads,
                           bins$Lower, bins$Upper)

  cat("\nDistribution of unique sequences per frequency bin:\n")
  print(bins[, c("Bin", "N_uniques", "Pct_reads")], row.names = FALSE)

  cat("\nTop 10 most abundant sequences:\n")
  print(head(df[order(-df$Count), ], 10), row.names = FALSE)
  cat("\n")
}
