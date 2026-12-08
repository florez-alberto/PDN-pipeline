#!/usr/bin/env Rscript
# ============================================================================
# 04_phenoGeno_charts.R — MSA + sequence logo of the top phenoGeno sequences
#                        per sample, plus the library-design heatmaps
#
# Usage:
#   Rscript R/04_phenoGeno_charts.R [--base DIR] [--top 50] [--skip-design] <sample> [<sample> ...]
#
#   For each sample, takes the top <n> sequences of
#   outputs/04_pheno_geno/<sample>_phenoGenoDF_Combinations.csv
#   ranked by observed genotypes and writes SVG figures to figures/02_pheno_geno/:
#     <sample>_msa_phenoGeno.svg and <sample>_seqlogo_phenoGeno.svg
#   Unless --skip-design is passed, also writes library_design_heatmap_{FR,RR}.svg.
#
# Example:
#   Rscript R/04_phenoGeno_charts.R demo_A demo_B
# ============================================================================

.local_dir <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(.local_dir, "common.R"))

suppressPackageStartupMessages({ library(ggplot2); library(reshape2) })

pa <- parse_args(commandArgs(trailingOnly = TRUE))
args <- pa$rest
base <- pa$base

o <- take_opt(args, "--top", "50");      args <- o$rest; top_n <- as.integer(o$val)
o <- take_flag(args, "--skip-design"); args <- o$rest; skip_design <- o$val

if (length(args) < 1) stop("Pass at least one sample, e.g.: Rscript R/04_phenoGeno_charts.R demo_A demo_B")

# Positional codon-usage probabilities of the two library designs:
# FR = fully randomised (NNS), RR = rationally randomised (DKS/NNS mix).
aminoacids <- c("*", "A", "C", "D", "E", "F", "G", "H", "I", "K", "L", "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")
prob_NNS <- c(1, 2, 1, 1, 1, 1, 2, 1, 1, 1, 3, 1, 1, 2, 1, 3, 3, 2, 2, 1, 1)
prob_DKS <- c(0, 0, 1, 0, 0, 1, 2, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 2, 1, 0)
positions_FR <- list(prob_NNS, rep(0, length(prob_NNS)), prob_NNS, prob_NNS, rep(0, length(prob_NNS)),
                     prob_NNS, rep(0, length(prob_NNS)), rep(0, length(prob_NNS)), rep(0, length(prob_NNS)),
                     rep(0, length(prob_NNS)), prob_NNS, prob_NNS, rep(0, length(prob_NNS)), prob_NNS,
                     rep(0, length(prob_NNS)))
positions_RR <- list(prob_DKS, rep(0, length(prob_DKS)), prob_DKS, rep(0, length(prob_DKS)), rep(0, length(prob_DKS)),
                     prob_NNS, prob_DKS, prob_DKS, prob_DKS, prob_DKS, rep(0, length(prob_DKS)), prob_DKS,
                     rep(0, length(prob_DKS)), rep(0, length(prob_DKS)), rep(0, length(prob_DKS)))

library_design_heatmap <- function(design = c("FR", "RR")) {
  design <- match.arg(design)
  pos <- if (design == "FR") positions_FR else positions_RR
  m <- matrix(unlist(pos), nrow = length(aminoacids), byrow = TRUE)
  df <- as.data.frame(m)
  df$aminoacid <- aminoacids
  colnames(df)[-ncol(df)] <- paste0("pos", seq_len(ncol(df) - 1))
  df_long <- melt(df, id.vars = "aminoacid")
  ggplot(df_long, aes(x = variable, y = aminoacid, fill = value)) +
    geom_tile(color = "white") +
    geom_text(aes(label = value), size = 3, vjust = 0.5) +
    scale_fill_gradient(low = "white", high = "gray") +
    labs(x = "Position", y = "Amino acid", title = paste0("Library design (", design, ") codon probabilities")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

outdir <- ensure_dir(fig_dir(base, "02_pheno_geno"))

for (sample in args) {
  pheno <- read_pheno_csv(pheno_csv(base, sample))
  if (nrow(pheno) == 0) {
    cat("No phenoGeno sequences for ", sample, ", skipping MSA/logo.\n", sep = "")
    next
  }
  tab <- pheno[order(pheno$number_of_elements_in_the_origin_list,
                     pheno$posible_combinations,
                     decreasing = TRUE), ]
  tab <- head(tab, top_n)
  labels <- paste(tab$number_of_elements_in_the_origin_list,
                  tab$posible_combinations, sep = "  ")

  msa_file  <- file.path(outdir, paste0(sample, "_msa_phenoGeno.svg"))
  logo_file <- file.path(outdir, paste0(sample, "_seqlogo_phenoGeno.svg"))
  save_msa(tab$sequence, labels, msa_file)
  save_seqlogo(tab$sequence, logo_file)
  cat("Wrote", msa_file, "and", logo_file, "\n")
}

if (!skip_design) {
  suppressPackageStartupMessages(library(svglite))
  for (d in c("FR", "RR")) {
    f <- file.path(outdir, paste0("library_design_heatmap_", d, ".svg"))
    ggsave(f, plot = library_design_heatmap(d), device = "svg", width = 8, height = 6, units = "in")
    cat("Wrote", f, "\n")
  }
}
