#!/usr/bin/env Rscript
# ============================================================================
# 09_processing_steps.R — read counts per processing stage, per sample
#
# Reads counts from outputs/metrics_summary.csv, which main.py writes on every run.
#
# Usage:
#   Rscript R/09_processing_steps.R [--base DIR] [--samples F_3,R_3]
#                                   [--metrics FILE] [--out DIR]
#
#   Writes processing_step_counts.svg to figures/00_quality_and_metrics/ (or --out)
#   and counts_table.* to outputs/00_phred/.
#
# Example:
#   Rscript R/09_processing_steps.R --samples F_2,F_3,R_2,R_3
# ============================================================================

.local_dir <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(.local_dir, "common.R"))

suppressPackageStartupMessages({ library(ggplot2); library(tidyr) })

pa <- parse_args(commandArgs(trailingOnly = TRUE))
args <- pa$rest
base <- pa$base

o <- take_opt(args, "--samples", "F_2,F_3,R_2,R_3"); args <- o$rest; samples <- strsplit(o$val, ",")[[1]]
o <- take_opt(args, "--metrics", NULL);           args <- o$rest; metrics_file <- o$val
o <- take_opt(args, "--out", NULL);               args <- o$rest; fig_outdir <- o$val
tab_outdir <- ensure_dir(data_dir(base, "00_phred"))
if (is.null(fig_outdir)) fig_outdir <- ensure_dir(fig_dir(base, "00_quality_and_metrics"))

metrics <- read_metrics(base, metrics_file)
data_tabled <- metrics_long(metrics, samples)   # steps, library, type_of_count, count (unique < 0)

step_order <- c("Raw reads", "Quality Filtering", "Primer Filtering", "Translation",
                "DNA Amber Filtering", "Protein Amber Filtering")
data_tabled$steps <- factor(data_tabled$steps, levels = step_order)
data_tabled$library <- factor(data_tabled$library, levels = samples)
linetype_palette <- setNames(c("dashed", "dotted", "solid", "dotdash")[seq_along(samples)], samples)

# barplot
p <- ggplot(data_tabled, aes(x = steps, col = library, y = count, linetype = library, group = library)) +
  geom_col(width = 3, position = position_dodge2(preserve = "single", width = 2),
           aes(linetype = library, color = "black"), linewidth = 1) +
  geom_hline(yintercept = 0, color = "black", size = 1) +
  geom_text(aes(label = count), color = "black", vjust = -1,
            position = position_dodge(width = 3), size = 2) +
  scale_linetype_manual(values = linetype_palette) +
  labs(x = "Processing steps", y = "Number of reads") +
  theme_minimal()

svg_file <- file.path(fig_outdir, "processing_step_counts.svg")
ggsave(svg_file, plot = p, width = 25, height = 25, units = "cm")
cat("Wrote", svg_file, "\n")

# counts table (percentages relative to raw reads)
reshaped <- as.data.frame(data_tabled %>% pivot_wider(names_from = type_of_count, values_from = count))
reshaped$pAll <- 0
reshaped$unique <- reshaped$unique * -1
for (lib in samples) {
  rows <- which(reshaped$library == lib)
  reshaped$pAll[rows]    <- round(reshaped$all[rows] / reshaped$all[rows[1]] * 100, 2)
  reshaped$pUnique[rows] <- round(reshaped$unique[rows] / reshaped$unique[rows[1]] * 100, 2)
}
reshaped <- reshaped[, c("steps", "library", "all", "pAll", "unique", "pUnique")]
reshaped$pAll <- paste0("(", reshaped$pAll, " %)")
reshaped$pUnique <- paste0("(", reshaped$pUnique, " %)")

table_pdf <- file.path(tab_outdir, "counts_table.pdf")
save_kable_table(reshaped, table_pdf)
