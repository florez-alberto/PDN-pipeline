#!/usr/bin/env Rscript
# ============================================================================
# 08_pipeline_metrics.R — sequencing metrics & quality retention barplot
#
# Reads read/unique-sequence retention counts from outputs/metrics_summary.csv,
# which main.py writes on every run.
#
# Usage:
#   Rscript R/08_pipeline_metrics.R [--base DIR] [--samples F_3,R_3]
#          [--labels "Fully Randomized,Rationally Randomized"]
#          [--metrics FILE] [--out FILE]
#
# Example (after running the pipeline on round-3 samples F_3 and R_3):
#   Rscript R/08_pipeline_metrics.R --samples F_3,R_3 \
#          --labels "Fully Randomized,Rationally Randomized"
# ============================================================================

.local_dir <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(.local_dir, "common.R"))

suppressPackageStartupMessages({ library(ggplot2); library(cowplot); library(svglite) })

pa <- parse_args(commandArgs(trailingOnly = TRUE))
args <- pa$rest
base <- pa$base

o <- take_opt(args, "--samples", "F_3,R_3"); args <- o$rest; samples <- strsplit(o$val, ",")[[1]]
o <- take_opt(args, "--labels", paste(samples, collapse = ",")); args <- o$rest
labels <- strsplit(o$val, ",")[[1]]
if (length(labels) != length(samples)) stop("--labels must have one label per --samples entry")
o <- take_opt(args, "--metrics", NULL); args <- o$rest; metrics_file <- o$val
o <- take_opt(args, "--out", NULL);     args <- o$rest; out_file <- o$val
if (is.null(out_file)) {
  out_file <- file.path(ensure_dir(fig_dir(base, "00_quality_and_metrics")),
                        paste0("pipeline_metrics_", paste(samples, collapse = "_"), ".svg"))
}

metrics <- read_metrics(base, metrics_file)
long <- metrics_long(metrics, samples)

# wide format for the two-panel figure: Metric x Library with All/Unique reads
metric_order <- rev(c("Raw Reads", "Quality Filtered", "Primer Filtered", "Translation (In-Frame)"))
step_of <- c("Raw Reads" = "Raw reads", "Quality Filtered" = "Quality Filtering",
             "Primer Filtered" = "Primer Filtering", "Translation (In-Frame)" = "Translation")
rows <- list()
for (lib in labels) {
  for (m in metric_order) {
    all_v <- long$count[long$library == samples[match(lib, labels)] &
                        long$steps == step_of[[m]] & long$type_of_count == "all"]
    uniq_v <- -long$count[long$library == samples[match(lib, labels)] &
                           long$steps == step_of[[m]] & long$type_of_count == "unique"]
    rows[[length(rows) + 1]] <- data.frame(Metric = factor(m, levels = metric_order),
                                           Library = factor(lib, levels = labels),
                                           All_Reads = all_v, Unique_Reads = uniq_v)
  }
}
df_r3 <- do.call(rbind, rows)

lib_palette <- setNames(rep(c("#010101", "#575655"), length.out = length(labels)), labels)
x_max <- ceiling(max(df_r3$All_Reads, df_r3$Unique_Reads) / 1e4 / 2) * 2   # even number, in 1e4 units
x_limits <- c(0, max(14, x_max))
x_breaks <- seq(0, x_limits[2], by = 2)

# Plot 1: all reads (scaled by 10^4)
p_all <- ggplot(df_r3, aes(x = All_Reads / 1e4, y = Metric, fill = Library)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65, color = "black", linewidth = 0.3) +
  geom_text(aes(label = format(All_Reads, big.mark = ",")),
            position = position_dodge(width = 0.75), hjust = -0.12, size = 2.4, fontface = "bold") +
  scale_fill_manual(values = lib_palette) +
  scale_x_continuous(limits = x_limits, breaks = x_breaks, expand = c(0, 0)) +
  labs(title = "All Reads", x = expression("Reads (" %*% 10^4 * ")"), y = NULL) +
  theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
        axis.text.y = element_text(face = "bold", color = "black", size = 9),
        axis.text.x = element_text(color = "black"),
        legend.position = "top", legend.title = element_blank())

# Plot 2: unique sequences (identical limits and ticks)
p_unique <- ggplot(df_r3, aes(x = Unique_Reads / 1e4, y = Metric, fill = Library)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65, color = "black", linewidth = 0.3) +
  geom_text(aes(label = format(Unique_Reads, big.mark = ",")),
            position = position_dodge(width = 0.75), hjust = -0.12, size = 2.4, fontface = "bold") +
  scale_fill_manual(values = lib_palette) +
  scale_x_continuous(limits = x_limits, breaks = x_breaks, expand = c(0, 0)) +
  labs(title = "Unique Sequences", x = expression("Unique Sequences (" %*% 10^4 * ")"), y = NULL) +
  theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(color = "black"), legend.position = "none")

# shared legend + combined panel (suppressWarnings: cowplot's get_legend warns
# about multiple guide-box components on newer ggplot2 — harmless, first is ours)
shared_legend <- suppressWarnings(cowplot::get_legend(p_all))
plots_row <- cowplot::plot_grid(p_all + theme(legend.position = "none"), p_unique,
                               ncol = 2, align = "h", axis = "tb", rel_widths = c(1.28, 1))
panel_title <- cowplot::ggdraw() +
  cowplot::draw_label(paste0("SEQUENCING METRICS & QUALITY RETENTION (", paste(samples, collapse = ", "), ")"),
                      fontface = "bold", size = 11, x = 0.02, hjust = 0)
panel_b <- cowplot::plot_grid(panel_title, shared_legend, plots_row, ncol = 1,
                              rel_heights = c(0.12, 0.1, 1))

ggsave(out_file, plot = panel_b, device = "svg", width = 8.0, height = 3.6, units = "in")
cat("Wrote", out_file, "\n")
print(df_r3[, c("Metric", "Library", "All_Reads", "Unique_Reads")], row.names = FALSE)
