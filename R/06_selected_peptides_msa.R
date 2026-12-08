#!/usr/bin/env Rscript
# ============================================================================
# 06_selected_peptides_msa.R — MSA + sequence logo + phylo tree of selected
#                             (or top abundant) peptides
#
# Usage:
#   Rscript R/06_selected_peptides_msa.R [--base DIR] [--sample S]
#          [--hits FILE] [--reference FILE] [--top 20] [--exclude A,B]
#          [--kd] [--out DIR]
#
#   When --hits <csv> is provided, uses those peptides (with optional KD values).
#   Otherwise requires --sample <S> and automatically takes the top --top most
#   abundant sequences from <S>_count_protein.csv.
#   If --reference <csv> is provided, adds those reference peptides to the
#   Hamming-distance phylogenetic trees, colored by group.
#
# Example:
#   Rscript R/06_selected_peptides_msa.R --sample demo_A --top 15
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

o <- take_opt(args, "--exclude", "");    args <- o$rest; exclude <- if (nzchar(o$val)) strsplit(o$val, ",")[[1]] else character(0)
o <- take_opt(args, "--hits", NULL);     args <- o$rest; hits_file <- o$val
o <- take_opt(args, "--reference", NULL);args <- o$rest; ref_file <- o$val
o <- take_opt(args, "--top", "20");      args <- o$rest; top_n <- as.integer(o$val)
o <- take_flag(args, "--kd");            args <- o$rest; use_kd <- o$val
o <- take_opt(args, "--sample", NULL);   args <- o$rest; sample <- o$val
o <- take_opt(args, "--out", NULL);      args <- o$rest; outdir <- o$val
if (is.null(outdir)) outdir <- ensure_dir(fig_dir(base, "03_selection_and_clustering"))

if (!is.null(hits_file)) {
  hits_df <- read_peptide_csv(hits_file)
} else if (!is.null(sample)) {
  cc <- read_count_csv(count_csv(base, sample))
  cc <- cc[!grepl("[*_]", cc$Sequence), ]
  cc <- cc[order(cc$Count, decreasing = TRUE), ]
  cc <- head(cc, top_n)
  if (nrow(cc) < 2) stop("Fewer than 2 sequences found in ", sample)
  hits_df <- data.frame(
    name     = paste0("Seq_", seq_len(nrow(cc))),
    sequence = cc$Sequence,
    kd       = rep(NA_real_, nrow(cc)),
    stringsAsFactors = FALSE
  )
} else {
  stop("Provide either --hits <csv> or --sample <sample_name>.")
}

if (length(exclude) > 0) {
  hits_df <- hits_df[!hits_df$name %in% exclude, ]
}
if (nrow(hits_df) < 2) stop("Need at least 2 sequences for MSA and phylogenetic tree.")

peps <- setNames(hits_df$sequence, hits_df$name)
kd_map <- setNames(hits_df$kd, hits_df$name)

msa_file  <- file.path(outdir, "selected_msa.svg")
logo_file <- file.path(outdir, "selected_seqlogo.svg")
save_msa(peps, names(peps), msa_file)
save_seqlogo(peps, logo_file)
cat("Wrote", msa_file, "and", logo_file, "\n")

# ---- phylo tree of the peptides (hamming distance on the amino-acid seqs) ----
suppressPackageStartupMessages({ library(stringdist); library(ape); library(ggtree); library(svglite) })

tree_peps <- peps
tree_group <- rep("selected", length(peps))
if (!is.null(ref_file)) {
  ref_df <- read_peptide_csv(ref_file)
  ref_peps <- setNames(ref_df$sequence, ref_df$name)
  tree_peps  <- c(tree_peps, ref_peps)
  tree_group <- c(tree_group, rep("reference", length(ref_peps)))
}

counts <- NULL
if (!is.null(sample)) {
  cc <- read_count_csv(count_csv(base, sample))
  counts <- setNames(cc$Count, cc$Sequence)
}

tip_labels <- sapply(seq_along(tree_peps), function(i) {
  s <- unname(tree_peps[i]); nm <- names(tree_peps)[i]
  parts <- character(0)
  if (use_kd && nm %in% names(kd_map) && !is.na(kd_map[[nm]])) {
    parts <- c(parts, paste0(kd_map[[nm]], " nM"))
  }
  if (!is.null(counts)) {
    parts <- c(parts, paste0("count ", if (s %in% names(counts)) counts[[s]] else "-"))
  }
  if (length(parts) > 0) paste0(s, " (", paste(parts, collapse = ", "), ")") else s
})
if (anyDuplicated(tip_labels)) {
  tip_labels <- paste0(tip_labels, " [", names(tree_peps), "]")
}

d <- stringdistmatrix(unname(tree_peps), unname(tree_peps), method = "hamming")
rownames(d) <- colnames(d) <- tip_labels
hc <- hclust(as.dist(d))

tip_df <- data.frame(label = tip_labels, group = tree_group, stringsAsFactors = FALSE)
grp_colors <- c("selected" = "#D55E00", "reference" = "#0072B2")

p_rect <- ggtree(hc, layout = "rectangular", size = 0.8) %<+% tip_df +
  geom_tiplab(aes(color = group), size = 3.5, fontface = "bold") +
  scale_color_manual(values = grp_colors) +
  theme(legend.position = "right", legend.title = element_blank())

p_circ <- ggtree(hc, layout = "circular", size = 0.8) %<+% tip_df +
  geom_tiplab(aes(color = group), size = 3.5, fontface = "bold") +
  scale_color_manual(values = grp_colors) +
  theme(legend.position = "right", legend.title = element_blank())

tree_rect_file <- file.path(outdir, "selected_tree.svg")
tree_circ_file <- file.path(outdir, "selected_tree_circular.svg")
ggsave(tree_rect_file, p_rect, device = "svg", width = 10, height = 6, units = "in")
ggsave(tree_circ_file, p_circ, device = "svg", width = 9, height = 9, units = "in")
cat("Wrote", tree_rect_file, "and", tree_circ_file, "\n")
