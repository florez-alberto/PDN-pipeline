#!/usr/bin/env bash
# ============================================================================
# run_mock_test.sh — end-to-end self-test of the annex1 NGS method pipeline
# using synthetic reads generated on the fly via mock-fastq-generator.
#
# Runs directly from the repository scripts without copying code into the
# output folder. Synthetic FASTQs are generated in a temporary directory and
# intermediate FASTQ files are removed once processing completes, leaving a
# structured output directory with figures, intermediate CSVs/metrics, and the
# main.py execution log.
#
# Usage:
#   ./run_mock_test.sh [WORKDIR]
#
#   WORKDIR   output directory (default: ./test_output inside this annex).
#             Recreated fresh on every run.
#
# Prerequisites: python3 + pip requirements (auto-installed if missing) and
# the R packages from R/requirements.R (checked, not auto-installed).
# ============================================================================
set -u

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ---- prerequisites ----------------------------------------------------------
if ! command -v python3 >/dev/null 2>&1; then echo "ERROR: python3 not found"; exit 1; fi
if ! command -v Rscript >/dev/null 2>&1; then echo "ERROR: Rscript not found"; exit 1; fi

if ! python3 -c "import pandas, numpy" 2>/dev/null; then
  echo "-- installing Python requirements"
  python3 -m pip install -r "$SCRIPT_DIR/requirements.txt"
fi
if ! python3 -c "import mock_fastq_generator" 2>/dev/null; then
  echo "-- installing mock-fastq-generator"
  python3 -m pip install mock-fastq-generator
fi

missing_r=$(Rscript -e 'pkgs <- c("ggplot2","reshape2","scales","gridExtra","cowplot","svglite","stringdist","ape","ggtree","tidyr","msa","ggseqlogo","ComplexHeatmap","Biostrings"); cat(setdiff(pkgs, rownames(installed.packages())), sep=" ")' 2>/dev/null)
if [ -n "$missing_r" ]; then
  echo "ERROR: missing R packages: $missing_r"
  echo "       install them first with:  Rscript $SCRIPT_DIR/R/requirements.R"
  exit 1
fi

# ---- output & temporary FASTQ staging directories ---------------------------
WORKDIR="${1:-$SCRIPT_DIR/test_output}"
case "$WORKDIR" in ""|"/"|"$HOME"|"$SCRIPT_DIR") echo "ERROR: refusing to use '$WORKDIR' as workdir"; exit 1;; esac
rm -rf "$WORKDIR"
mkdir -p "$WORKDIR"

TMP_INPUT="$(mktemp -d)"
trap 'rm -rf "$TMP_INPUT"' EXIT

cd "$SCRIPT_DIR" || exit 1
echo "Output directory    : $WORKDIR"
echo "Temporary FASTQ dir : $TMP_INPUT"

# ---- test steps -------------------------------------------------------------
FAILURES=0
step() {
  echo
  echo "==================================================================="
  echo "== $*"
  echo "==================================================================="
  if "$@"; then echo ">> PASS"; else echo ">> FAIL"; FAILURES=$((FAILURES + 1)); fi
}

# 1. Generate and process one mock library via main.py --mock
step python3 -B "$SCRIPT_DIR/main.py" \
  --input-dir "$TMP_INPUT" \
  --output-dir "$WORKDIR" \
  --mock --mock-sequences 2000 --mock-name mock_sample.fastq \
  --mock-noise 0.01 --mock-score-noise 2.0 --phred

# 2. Generate two additional multi-clone mock libraries (simulating Round 2 vs Round 3)
step python3 -B -c "import utils_ngs; utils_ngs.generate_mock_fastq('$TMP_INPUT/demo_A.fastq', number_of_sequences=2000, noise_level=0.01, score_noise=2.0, templates=utils_ngs.SYNTHETIC_LIBRARY_A); utils_ngs.generate_mock_fastq('$TMP_INPUT/demo_B.fastq', number_of_sequences=2000, noise_level=0.01, score_noise=2.0, templates=utils_ngs.SYNTHETIC_LIBRARY_B)"

# 3. Run the Python pipeline over all generated inputs
step python3 -B "$SCRIPT_DIR/main.py" \
  --input-dir "$TMP_INPUT" \
  --output-dir "$WORKDIR" \
  --phred

# 4. Run all R downstream visualization & analysis scripts in pipeline order
step Rscript "$SCRIPT_DIR/R/00_phred_plot.R" --base "$WORKDIR" mock_sample MOCK demo_A A demo_B B
step Rscript "$SCRIPT_DIR/R/01_count_summary.R" --base "$WORKDIR" mock_sample demo_A demo_B
step Rscript "$SCRIPT_DIR/R/02_cumsum_plot.R" --base "$WORKDIR" mock_sample
step Rscript "$SCRIPT_DIR/R/02_cumsum_plot.R" --base "$WORKDIR" demo_A
step Rscript "$SCRIPT_DIR/R/02_cumsum_plot.R" --base "$WORKDIR" demo_B
step Rscript "$SCRIPT_DIR/R/03_phenoGeno_tables.R" --base "$WORKDIR" demo_A demo_B
step Rscript "$SCRIPT_DIR/R/04_phenoGeno_charts.R" --base "$WORKDIR" demo_A demo_B
step Rscript "$SCRIPT_DIR/R/05_selection_table.R" --base "$WORKDIR" --samples mock_sample,demo_A,demo_B
step Rscript "$SCRIPT_DIR/R/06_selected_peptides_msa.R" --base "$WORKDIR" --sample demo_A --top 15
step Rscript "$SCRIPT_DIR/R/07_clustering.R" --base "$WORKDIR" --min-count 5 demo_A
step Rscript "$SCRIPT_DIR/R/08_pipeline_metrics.R" --base "$WORKDIR" --samples demo_A,demo_B --labels "Demo A,Demo B"
step Rscript "$SCRIPT_DIR/R/09_processing_steps.R" --base "$WORKDIR" --samples mock_sample,demo_A,demo_B

# ---- clean intermediate FASTQ files (keep figures, CSVs, metrics, and logs) -
rm -rf "$WORKDIR/outputs/01_trim"
rm -f "$WORKDIR"/outputs/02_filter/*.fastq "$WORKDIR"/outputs/02_filter/*.fastq.gz

# ---- report -----------------------------------------------------------------
echo
echo "==== output files produced in $WORKDIR ===="
find "$WORKDIR" -type f | sort
echo
if [ "$FAILURES" -eq 0 ]; then
  echo "ALL TESTS PASSED — inspect $WORKDIR/figures and $WORKDIR/outputs (logs in $WORKDIR/outputs/logs/)"
else
  echo "$FAILURES STEP(S) FAILED — see the FAIL lines above; outputs in $WORKDIR"
  exit 1
fi
