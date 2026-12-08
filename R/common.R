# ============================================================================
# common.R — shared helpers for all annex1 R scripts
#
# PATH CONVENTION (no absolute paths anywhere):
#   Every script in R/ resolves the annex root ("base") in this order:
#     1. a `--base <dir>` option on the command line
#     2. the NGS_BASE environment variable
#     3. auto-detected: the parent directory of this R/ folder
#   Inputs/outputs are always relative to base, e.g.:
#     <base>/outputs/03_counts/F_3_count_protein.csv
#     <base>/figures/01_abundance/F_3_cumsum.svg
#
#   Example:
#     Rscript R/02_cumsum_plot.R F_3
#     Rscript R/02_cumsum_plot.R --base /path/to/annex1 F_3
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

# Prevent non-interactive Rscript runs from creating stray Rplots.pdf files
if (!interactive()) {
  options(device = function(...) grDevices::pdf(NULL))
}

# ---- locate this script (works under Rscript --file=...) --------------------
script_file <- function() {
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(f) > 0) normalizePath(f[1], mustWork = FALSE) else ""
}

script_dir <- function() {
  f <- script_file()
  if (nzchar(f)) dirname(f) else getwd()
}

script_name <- function() {
  f <- script_file()
  if (nzchar(f)) basename(f) else "R_session"
}

.log_env <- new.env(parent = emptyenv())

setup_r_logging <- function(base, log_file = NULL, raw_args = character(0)) {
  if (isTRUE(.log_env$initialized)) return(invisible(.log_env$log_file))
  if (is.null(log_file) || !nzchar(log_file)) {
    env_log <- Sys.getenv("NGS_R_LOG", unset = NA_character_)
    log_file <- if (!is.na(env_log) && nzchar(env_log)) {
      env_log
    } else {
      file.path(data_dir(base, "logs"), "r_analysis.log")
    }
  }
  ensure_dir(dirname(log_file))
  con <- file(log_file, open = "at")
  .log_env$con <- con
  .log_env$log_file <- log_file
  .log_env$initialized <- TRUE

  cat("============================================================\n", file = con)
  cat(sprintf("[%s] %s %s\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
              script_name(),
              paste(raw_args, collapse = " ")),
      file = con)
  flush(con)

  sink(con, split = TRUE)
  globalCallingHandlers(
    message = function(m) {
      cat("[MESSAGE] ", conditionMessage(m), file = con, sep = "")
      flush(con)
    },
    warning = function(w) {
      cat("[WARNING] ", conditionMessage(w), "\n", file = con, sep = "")
      flush(con)
    },
    error = function(e) {
      cat("[ERROR] ", conditionMessage(e), "\n", file = con, sep = "")
      flush(con)
    }
  )
  reg.finalizer(.log_env, function(e) {
    if (sink.number() > 0) sink(NULL)
    try(close(e$con), silent = TRUE)
  }, onexit = TRUE)

  invisible(log_file)
}

# ---- parse command line: pulls out `--base <dir>` and `--log-file <file>` ----
parse_args <- function(args) {
  raw_args <- args
  base <- Sys.getenv("NGS_BASE", unset = NA_character_)
  if (is.na(base) || base == "") {
    base <- normalizePath(file.path(script_dir(), ".."), mustWork = FALSE)
  }
  rest <- args
  if (length(rest) >= 2 && rest[1] == "--base") {
    base <- normalizePath(rest[2], mustWork = FALSE)
    rest <- rest[-c(1, 2)]
  }
  lf <- take_opt(rest, "--log-file", NULL)
  rest <- lf$rest
  setup_r_logging(base, log_file = lf$val, raw_args = raw_args)
  list(base = base, rest = rest)
}

# ---- pull a `--key value` option out of the remaining args ------------------
# usage: opt <- take_opt(args, "--k", default = 20); args <- opt$rest; k <- opt$val
take_opt <- function(args, key, default = NULL) {
  if (key %in% args) {
    i <- which(args == key)[1]
    if (i < length(args)) return(list(val = args[i + 1], rest = args[-c(i, i + 1)]))
  }
  list(val = default, rest = args)
}

# ---- pull a boolean `--flag` (no value) out of the args ----------------------
take_flag <- function(args, flag) {
  hit <- flag %in% args
  list(val = hit, rest = args[args != flag])
}

# ---- cutree that never asks for more clusters than there are tips ------------
cutree_safe <- function(hc, k) {
  k <- min(k, length(hc$order))
  if (k < 1) stop("Nothing to cluster.")
  if (k < length(hc$order)) message("Note: only ", length(hc$order), " sequences passed the filter; using k = ", k)
  cutree(hc, k = k)
}

# ---- path helpers ------------------------------------------------------------
output_root <- function(base) {
  out <- Sys.getenv("NGS_OUTPUT", unset = NA_character_)
  if (!is.na(out) && out != "") return(normalizePath(out, mustWork = FALSE))
  if (dir.exists(file.path(base, "output"))) return(file.path(base, "output"))
  if (dir.exists(file.path(base, "outputs")) || dir.exists(file.path(base, "figures"))) {
    return(base)
  }
  file.path(base, "output")
}

data_dir <- function(base, sub = NULL) {
  root <- file.path(output_root(base), "outputs")
  if (is.null(sub) || !nzchar(sub)) root else file.path(root, sub)
}

fig_dir <- function(base, sub = NULL) {
  root <- file.path(output_root(base), "figures")
  if (is.null(sub) || !nzchar(sub)) root else file.path(root, sub)
}

step_dir   <- function(base, step) data_dir(base, step)
ensure_dir <- function(d) { dir.create(d, recursive = TRUE, showWarnings = FALSE); invisible(d) }

# Resolve a sample name or an explicit file path to a pipeline CSV.
#   count_csv(base, "demo_A") -> <output_root>/outputs/03_counts/demo_A_count_protein.csv
count_csv <- function(base, sample, kind = "count_protein") {
  if (file.exists(sample)) return(normalizePath(sample))
  p <- file.path(data_dir(base, "03_counts"), paste0(sample, "_", kind, ".csv"))
  if (!file.exists(p)) stop("File not found: ", p, "\nRun main.py first, or pass a full path.")
  p
}
pheno_csv <- function(base, sample) {
  if (file.exists(sample)) return(normalizePath(sample))
  p <- file.path(data_dir(base, "04_pheno_geno"), paste0(sample, "_phenoGenoDF_Combinations.csv"))
  if (!file.exists(p)) stop("File not found: ", p, "\nRun main.py first, or pass a full path.")
  p
}
phred_csv <- function(base, sample) {
  if (file.exists(sample)) return(normalizePath(sample))
  p <- file.path(data_dir(base, "00_phred"), paste0(sample, "_phred.csv"))
  if (!file.exists(p)) stop("File not found: ", p, "\nRun main.py --phred first, or pass a full path.")
  p
}

# ---- pipeline metrics (written by main.py as outputs/metrics_summary.csv) ----
read_metrics <- function(base, file = NULL) {
  f <- if (is.null(file)) file.path(data_dir(base), "metrics_summary.csv") else file
  if (!file.exists(f)) stop("File not found: ", f, "\nRun main.py first (it writes outputs/metrics_summary.csv).")
  read.csv(f, stringsAsFactors = FALSE)
}

# Long-format metrics table for the processing-steps figures.
#   metrics_long(read_metrics(base), c("F_3", "R_3"))
# Columns: steps, library, type_of_count ("all"/"unique"), count
# (unique counts are negative, so they plot below zero like the legacy figures)
metrics_long <- function(metrics, samples) {
  steps <- c("Raw reads", "Quality Filtering", "Primer Filtering", "Translation",
             "DNA Amber Filtering", "Protein Amber Filtering")
  all_cols    <- c("raw_reads", "filtered_reads", "primer_reads", "protein_reads",
                   "tag_dna_reads", "tag_protein_reads")
  unique_cols <- c("raw_unique", "filtered_unique", "primer_unique", "protein_unique",
                   "tag_dna_unique", "tag_protein_unique")
  rows <- list()
  for (s in samples) {
    m <- metrics[metrics$sample == s, ]
    if (nrow(m) == 0) stop("Sample not found in metrics: ", s)
    for (i in seq_along(steps)) {
      rows[[length(rows) + 1]] <- data.frame(steps = steps[i], library = s,
                                             type_of_count = "all", count = m[[all_cols[i]]])
      rows[[length(rows) + 1]] <- data.frame(steps = steps[i], library = s,
                                             type_of_count = "unique", count = -m[[unique_cols[i]]])
    }
  }
  do.call(rbind, rows)
}

# ---- readers -----------------------------------------------------------------
read_count_csv <- function(path) {
  df <- read.csv(path, stringsAsFactors = FALSE)
  colnames(df) <- c("Sequence", "Count")
  df
}
read_pheno_csv <- function(path) {
  read.csv(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
}

# Read an optional user-supplied peptide table CSV (columns: sequence, optional name, optional kd)
read_peptide_csv <- function(path) {
  if (!file.exists(path)) stop("Peptide table not found: ", path)
  df <- read.csv(path, stringsAsFactors = FALSE)
  lc <- tolower(colnames(df))
  seq_col <- which(lc %in% c("sequence", "seq", "peptide"))[1]
  if (is.na(seq_col)) stop("Peptide CSV must contain a 'sequence' column: ", path)
  name_col <- which(lc %in% c("name", "id", "label", "peptide_id"))[1]
  kd_col   <- which(lc %in% c("kd", "kd_nm", "affinity"))[1]
  data.frame(
    name     = if (!is.na(name_col)) as.character(df[[name_col]]) else paste0("Pep_", seq_len(nrow(df))),
    sequence = as.character(df[[seq_col]]),
    kd       = if (!is.na(kd_col)) suppressWarnings(as.numeric(df[[kd_col]])) else rep(NA_real_, nrow(df)),
    stringsAsFactors = FALSE
  )
}

# ---- MSA + sequence-logo helpers (SVG outputs) -------------------------------
pdf_to_svg <- function(pdf_path, svg_path) {
  if (nzchar(Sys.which("pdf2svg"))) {
    status <- system2("pdf2svg", c(pdf_path, svg_path), stdout = FALSE, stderr = FALSE)
    if (status == 0 && file.exists(svg_path)) return(TRUE)
  }
  if (nzchar(Sys.which("pdftocairo"))) {
    status <- system2("pdftocairo", c("-svg", pdf_path, svg_path), stdout = FALSE, stderr = FALSE)
    if (status == 0 && file.exists(svg_path)) return(TRUE)
  }
  if (nzchar(Sys.which("inkscape"))) {
    status <- system2(
      "inkscape",
      c("--export-type=svg", paste0("--export-filename=", svg_path), pdf_path),
      env = c("HOME=/tmp"),
      stdout = FALSE,
      stderr = FALSE
    )
    if (status == 0 && file.exists(svg_path)) return(TRUE)
  }
  FALSE
}

save_msa <- function(seqs, names, file, showNames = "right") {
  suppressPackageStartupMessages({ library(msa); library(Biostrings) })
  ensure_dir(dirname(file))
  target_abs <- normalizePath(file, mustWork = FALSE)

  tmp_dir <- tempfile("msa_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  old_wd <- getwd()
  setwd(tmp_dir)
  on.exit({
    setwd(old_wd)
    unlink(tmp_dir, recursive = TRUE)
  }, add = TRUE)

  set1 <- AAStringSet(seqs)
  names(set1) <- names
  seqAln <- msa(set1, type = "protein", order = "input")
  msaPrettyPrint(seqAln, file = "msa.pdf",
    showNames = showNames, showLogo = "bottom", showNumber = "none",
    logoColors = "chemical", shadingMode = "similar",
    consensusColors = "HotCold", shadingColors = "grays",
    showConsensus = "none", showLegend = FALSE, askForOverwrite = FALSE)

  tmp_pdf <- file.path(tmp_dir, "msa.pdf")
  if (!file.exists(tmp_pdf)) stop("msaPrettyPrint did not produce a PDF for ", file)

  if (grepl("\\.svg$", target_abs, ignore.case = TRUE)) {
    if (!pdf_to_svg(tmp_pdf, target_abs)) {
      fallback <- sub("\\.svg$", ".pdf", target_abs, ignore.case = TRUE)
      file.copy(tmp_pdf, fallback, overwrite = TRUE)
      message("No PDF-to-SVG converter (pdf2svg/pdftocairo/inkscape) found; wrote ", fallback)
      return(invisible(fallback))
    }
  } else {
    file.copy(tmp_pdf, target_abs, overwrite = TRUE)
  }
  invisible(file)
}

save_seqlogo <- function(seqs, file, width = 10, height = 5) {
  suppressPackageStartupMessages({ library(ggseqlogo); library(svglite) })
  ensure_dir(dirname(file))
  p <- ggseqlogo(seqs, method = "probability")
  ggsave(p, file = file, device = "svg", width = width, height = height, units = "in")
  invisible(file)
}

# ---- latex table export --------------------------------------------------------
# Save a data frame as a table image (kableExtra::as_image) when kableExtra is
# usable; otherwise fall back to a CSV + plain .tex tabular, so the scripts
# still produce usable output on minimal R installations.
save_kable_table <- function(df, file, col_widths = NULL, font_size = 8) {
  if (requireNamespace("kableExtra", quietly = TRUE) && requireNamespace("knitr", quietly = TRUE)) {
    ok <- tryCatch({
      suppressPackageStartupMessages({ library(knitr); library(kableExtra) })
      k <- kable(df, format = "latex", row.names = FALSE, escape = FALSE, booktabs = TRUE)
      k <- kable_styling(k, font_size = font_size, full_width = TRUE)
      if (!is.null(col_widths)) {
        for (i in seq_along(col_widths)) {
          k <- column_spec(k, i, width = col_widths[i], monospace = (i == 1))
        }
      }
      as_image(k, file = file)
      TRUE
    }, error = function(e) {
      message("kableExtra image export failed (", conditionMessage(e), "); writing CSV + .tex instead")
      FALSE
    })
    if (ok) { cat("Wrote", file, "\n"); return(invisible(TRUE)) }
  }
  csv_file <- sub("\\.[^.]+$", ".csv", file)
  tex_file <- sub("\\.[^.]+$", ".tex", file)
  write.csv(df, csv_file, row.names = FALSE)
  cols <- paste0("l", paste(rep("l", ncol(df) - 1), collapse = ""))
  lines <- c("\\begin{tabular}{%s}", "\\hline",
             paste(paste(names(df), collapse = " & "), "\\\\"),
             "\\hline",
             apply(df, 1, function(r) paste(paste(r, collapse = " & "), "\\\\")),
             "\\hline", "\\end{tabular}")
  lines[1] <- sprintf(lines[1], cols)
  writeLines(lines, tex_file)
  cat("Wrote", csv_file, "and", tex_file, "\n")
  invisible(FALSE)
}

# ---- palettes ------------------------------------------------------------------
publication_palette <- c("#0072B2", "#D55E00", "#CC79A7", "#56B4E9", "#009999",
                         "#1B9E77", "#7e554a", "#7570B3", "#66A61E", "#E7298A",
                         "#2ECC71", "#800000", "#993300", "#666633", "#004466",
                         "#660066", "#003300", "#000000", "#333333", "#666666")
