# Install the R packages needed by the scripts in this folder.
# Run once per R installation:  Rscript R/requirements.R
#
# Note: the MSA plots (save_msa in common.R) use msa::msaPrettyPrint, which
# needs a LaTeX toolchain (pdflatex) to produce PDFs; without it you get the
# intermediate .tex file, which can be compiled manually.

pkgs_cran <- c("ggplot2", "reshape2", "scales", "gridExtra", "cowplot", "svglite",
               "stringdist", "ape", "ggtree", "tidyr", "RColorBrewer", "devtools",
               "phytools", "seqinr", "ggsci", "circlize", "knitr", "kableExtra")
pkgs_bioc <- c("Biostrings", "msa", "ggseqlogo", "ComplexHeatmap")

install.packages(setdiff(pkgs_cran, rownames(installed.packages())))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(setdiff(pkgs_bioc, rownames(installed.packages())), ask = FALSE)
