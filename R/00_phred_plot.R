#!/usr/bin/env Rscript
# ============================================================================
# 00_phred_plot.R — per-position Phred quality score plot
#
# Usage:
#   Rscript R/00_phred_plot.R [--base DIR] [--threshold 65] [--roi 15,110]
#                             [--out FILE] <sample> <label> [<sample> <label> ...]
#
#   <sample> is either a sample name (resolved to
#   <base>/outputs/00_phred/<sample>_phred.csv, produced by `main.py --phred`)
#   or a full path to a Phred CSV. <label> is the legend name, e.g. F3.
#
# Example:
#   Rscript R/00_phred_plot.R F_3 F3 R_3 R3
# ============================================================================

# locate and source common.R next to this script
.local_dir <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(.local_dir, "common.R"))

pa <- parse_args(commandArgs(trailingOnly = TRUE))
args <- pa$rest
base <- pa$base

o <- take_opt(args, "--threshold", "65"); args <- o$rest; threshold <- as.numeric(o$val)
o <- take_opt(args, "--roi", "15,110");       args <- o$rest; roi <- as.numeric(strsplit(o$val, ",")[[1]])
o <- take_opt(args, "--out", NULL);           args <- o$rest; out_file <- o$val

if (length(args) < 2 || length(args) %% 2 != 0) {
  stop("Pass sample/label pairs, e.g.: Rscript R/00_phred_plot.R F_3 F3 R_3 R3")
}

samples <- args[seq(1, length(args), by = 2)]
labels  <- args[seq(2, length(args), by = 2)]

all_phred <- data.frame()
for (i in seq_along(samples)) {
  df <- read.csv(phred_csv(base, samples[i]))
  df$library <- labels[i]
  all_phred <- rbind(all_phred, df)
}

# mean and sd per position and library
mean_sd <- merge(
  aggregate(Phred.Score ~ Position + library, data = all_phred, FUN = mean),
  aggregate(Phred.Score ~ Position + library, data = all_phred, FUN = sd),
  by = c("Position", "library")
)
colnames(mean_sd) <- c("Position", "library", "mean", "sd")
mean_sd$Position <- mean_sd$Position + 1   # positions are 0-based in the csv
mean_sd$library <- factor(mean_sd$library, levels = labels)

lib_colors    <- setNames(rep(c("#010101", "#575655"), length.out = length(labels)), labels)
lib_linetypes <- setNames(c("dashed", "solid", "dotted", "dotdash")[seq_along(labels)], labels)

p_phred <- ggplot(mean_sd, aes(x = Position, group = library)) +
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd, fill = library), alpha = 0.25, show.legend = FALSE) +
  geom_line(aes(y = mean + sd, color = library, linetype = library), linewidth = 0.55) +
  geom_line(aes(y = mean - sd, color = library, linetype = library), linewidth = 0.55) +
  geom_line(aes(y = mean,     color = library, linetype = library), linewidth = 0.8) +
  geom_hline(yintercept = threshold, color = "red", linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = roi, color = "red", linetype = "dashed", linewidth = 0.5) +
  annotate("text", x = mean(roi), y = max(mean_sd$mean + mean_sd$sd) + 0.5,
           label = "Region of interest", fontface = "italic", size = 3.6, hjust = 0.5) +
  scale_color_manual(values = lib_colors) +
  scale_fill_manual(values = lib_colors) +
  scale_linetype_manual(values = lib_linetypes) +
  scale_x_continuous(limits = c(1, max(mean_sd$Position)), expand = c(0.01, 0)) +
  labs(x = "Position", y = "Phred Score") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.6),
    axis.title = element_text(face = "bold", size = 11),
    axis.text = element_text(color = "black", size = 9),
    legend.position = "right",
    legend.title = element_blank()
  )

if (is.null(out_file)) {
  out_file <- file.path(fig_dir(base, "00_quality_and_metrics"),
                        paste0("phred_score_", paste(labels, collapse = "_"), ".svg"))
}
ensure_dir(dirname(out_file))
suppressPackageStartupMessages(library(svglite))
ggsave(out_file, plot = p_phred, device = "svg", width = 6.0, height = 4.0, units = "in")
cat("Wrote", out_file, "\n")
