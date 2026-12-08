#!/usr/bin/env Rscript
# ============================================================================
# 03_phenoGeno_tables.R — phenotype/genotype summary tables per sample
#
# Usage:
#   Rscript R/03_phenoGeno_tables.R [--base DIR] [--top 20] [--hits FILE] <sample> [<sample> ...]
#
#   For each sample, merges outputs/04_pheno_geno/
#   <sample>_phenoGenoDF_Combinations.csv with <sample>_count_protein.csv and
#   prints to the console/log:
#     - (when --hits <csv> is supplied) summary for those evaluated peptides
#     - the top <n> sequences ranked by observed genotypes
#
# Example:
#   Rscript R/03_phenoGeno_tables.R demo_A demo_B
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

o <- take_opt(args, "--top", "20");  args <- o$rest; top_n <- as.integer(o$val)
o <- take_opt(args, "--hits", NULL); args <- o$rest; hits_file <- o$val

if (length(args) < 1) stop("Pass at least one sample, e.g.: Rscript R/03_phenoGeno_tables.R demo_A demo_B")

hits_df <- if (!is.null(hits_file)) read_peptide_csv(hits_file) else NULL

for (sample in args) {
  pheno <- read_pheno_csv(pheno_csv(base, sample))
  counts <- read_count_csv(count_csv(base, sample))
  colnames(counts) <- c("sequence", "count")
  tab <- merge(pheno, counts, by = "sequence")

  if (!is.null(hits_df)) {
    cat("\n=== ", sample, " EVALUATED PEPTIDES SUMMARY TABLE ===\n", sep = "")
    matched_idx <- match(tab$sequence, hits_df$sequence)
    valid <- which(!is.na(matched_idx))
    if (length(valid) > 0) {
      m <- data.frame(
        Name     = hits_df$name[matched_idx[valid]],
        Sequence = tab$sequence[valid],
        Count    = tab$count[valid],
        Possible = tab$posible_combinations[valid],
        Observed = tab$number_of_elements_in_the_origin_list[valid],
        stringsAsFactors = FALSE
      )
      m <- m[order(-m$Observed, -m$Count), ]
      for (i in seq_len(nrow(m))) {
        cat(sprintf("%-8s | Sequence: %-15s | Count: %-6d | Possible Combinations: %-5s | Observed Genotypes: %-5s\n",
                    m$Name[i], m$Sequence[i], m$Count[i], as.character(m$Possible[i]), as.character(m$Observed[i])))
      }
    } else {
      cat("None of the peptides in ", hits_file, " were found in this sample.\n", sep = "")
    }
  }

  cat("\n=== TOP ", sample, " SEQUENCES BY HIGHEST OBSERVED GENOTYPES ===\n", sep = "")
  top <- head(tab[order(tab$number_of_elements_in_the_origin_list,
                         tab$posible_combinations,
                         tab$count, decreasing = TRUE), ], top_n)
  if (nrow(top) == 0) {
    cat("No sequences passed the phenoGeno threshold in this sample.\n\n")
    next
  }
  for (i in seq_len(nrow(top))) {
    cat(sprintf("Rank %2d | Sequence: %-15s | Observed Genotypes: %-5s | Possible Combinations: %-5s | Count: %-6d\n",
                i, top$sequence[i],
                as.character(top$number_of_elements_in_the_origin_list[i]),
                as.character(top$posible_combinations[i]),
                top$count[i]))
  }
  cat("\n")
}
