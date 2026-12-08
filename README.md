# Phage Display NGS Processing & Analysis Pipeline

Computational method code used to process, filter, quantify, and visualize
next-generation sequencing (NGS) data from phage display selection experiments.

The complete pipeline can be run on your own datasets (`--input-dir` /
`--output-dir`) or verify the workflow end-to-end on synthetic reads generated
on the fly with `mock-fastq-generator` via `./run_mock_test.sh`.

## Repository Structure

```
PDN-pipeline/
├── README.md
├── requirements.txt                Python dependencies (pandas, numpy, mock-fastq-generator)
├── main.py                         Python pipeline driver (trim → filter → count → phenoGeno)
├── utils_ngs.py                    Sequence processing, translation, phenoGeno & mock-FASTQ helpers
├── run_mock_test.sh                End-to-end verification using synthetic FASTQ reads
├── R/
│   ├── common.R                    Shared path resolution, logging, and SVG/table export helpers
│   ├── requirements.R              CRAN and Bioconductor package installer
│   ├── 00_phred_plot.R             Per-position Phred quality score profiles
│   ├── 01_count_summary.R          Unique protein frequency distribution summaries
│   ├── 02_cumsum_plot.R            Cumulative abundance, amino-acid heatmap, MSA & sequence logo
│   ├── 03_phenoGeno_tables.R       Phenotype-to-genotype diversity tables
│   ├── 04_phenoGeno_charts.R       PhenoGeno MSA, sequence logo & NNS/DKS library design heatmaps
│   ├── 05_selection_table.R        Cross-sample peptide summary & cluster assignment table
│   ├── 06_selected_peptides_msa.R  MSA, sequence logo & Hamming phylogenetic trees
│   ├── 07_clustering.R             Hamming-distance clustering & circular dendrogram
│   ├── 08_pipeline_metrics.R       Sequencing retention & unique-sequence yield panel
│   └── 09_processing_steps.R       Read and unique counts across processing stages
└── test_output/                    Generated on demand by ./run_mock_test.sh
```

## Installation

```bash
pip install -r requirements.txt
Rscript R/requirements.R
```

> **Note:** MSA figures are rendered with `msa::msaPrettyPrint` (`pdflatex`) and
> converted to `.svg` using `pdf2svg`, `pdftocairo`, or `inkscape` (falling back
> to `.pdf` if none is installed). Table exports via `save_kable_table()` use
> `kableExtra::as_image` when available and otherwise write `.csv` and `.tex`
> files under `outputs/`.

## Quick Verification (Synthetic Reads)

Run the self-test to verify the entire Python and R workflow without external
sequencing files:

```bash
./run_mock_test.sh
# Or write test outputs to a custom directory:
./run_mock_test.sh /path/to/test_output
```

`run_mock_test.sh` executes the repository scripts directly without duplicating
code into `test_output/`:

1. Generates multi-clone synthetic FASTQ libraries (with mutation and Phred score
   noise) in a temporary directory via `mock-fastq-generator`.
2. Runs `main.py --phred`, writing tabular counts, metrics, and execution logs
   to `test_output/outputs/`.
3. Executes `R/00`–`R/09` against `test_output`, writing SVG figures to
   `test_output/figures/` and R logs to `test_output/outputs/logs/r_analysis.log`.
4. Removes temporary FASTQ files, leaving a structured output directory:

```
test_output/
├── figures/
│   ├── 00_quality_and_metrics/      Phred quality profiles, stage counts & retention metrics (.svg)
│   ├── 01_abundance/                Cumulative abundance, AA heatmaps, MSAs & sequence logos (.svg)
│   ├── 02_pheno_geno/               PhenoGeno MSAs, logos & library design heatmaps (.svg)
│   └── 03_selection_and_clustering/ Selected-peptide MSAs, logos, trees & dendrograms (.svg)
└── outputs/
    ├── logs/
    │   ├── main.log                 Python pipeline execution log
    │   └── r_analysis.log           R analysis (R/00–R/09) summary and execution log
    ├── metrics_summary.csv          Per-sample read and unique sequence retention metrics
    ├── 00_phred/                    Per-position Phred CSVs & stage count table (.csv/.tex)
    ├── 02_filter/                   Filtered unique read counts (*_filteredtotalunique.csv)
    ├── 03_counts/                   DNA, protein, and amber-free protein count CSVs
    ├── 04_pheno_geno/               Phenotype-to-genotype maps & codon diversity rankings
    └── 05_selection/                Cross-sample selection table (.csv/.tex) & cluster CSVs
```

## Running on Experimental Data

Place your `.fastq` or `.fastq.gz` files in an input directory (e.g.,
`/path/to/fastq/`) and run `main.py` followed by the R analysis scripts:

```bash
# 1. Process raw FASTQ reads (trimming, quality filtering, counting, phenoGeno)
python3 main.py --input-dir /path/to/fastq --output-dir /path/to/results --phred

# 2. Generate figures and summary tables (example using round-3 samples F_3 and R_3)
Rscript R/00_phred_plot.R --base /path/to/results F_3 F3 R_3 R3
Rscript R/01_count_summary.R --base /path/to/results F_3 R_3
Rscript R/02_cumsum_plot.R --base /path/to/results F_3
Rscript R/03_phenoGeno_tables.R --base /path/to/results F_3 R_3
Rscript R/04_phenoGeno_charts.R --base /path/to/results F_3 R_3
Rscript R/05_selection_table.R --base /path/to/results --samples F_3,R_3
Rscript R/06_selected_peptides_msa.R --base /path/to/results --sample F_3 --top 20
Rscript R/07_clustering.R --base /path/to/results F_3
Rscript R/08_pipeline_metrics.R --base /path/to/results --samples F_3,R_3 --labels "Fully Randomized,Rationally Randomized"
Rscript R/09_processing_steps.R --base /path/to/results --samples F_3,R_3
```

By default, `R/03`, `R/05`, `R/06`, and `R/07` operate directly on the top
sequences discovered in your dataset (no study-specific peptide sequences are
hardcoded). To evaluate a custom peptide panel (for example, with screening
$K_D$ values) or compare against reference sequences, pass `--hits path/to/hits.csv`
(columns: `sequence`, optional `name`, optional `kd`) and/or
`--reference path/to/refs.csv` (with `--kd`).

### `main.py` Options

| Flag | Description |
|---|---|
| `--input-dir DIR` | Directory containing input `.fastq` / `.fastq.gz` files (default: `<path>/NGS_input`) |
| `--output-dir DIR` | Base directory where `outputs/` and `figures/` are created (default: `<path>/output`) |
| `--log-file FILE` | Log file path (default: `<output-dir>/outputs/logs/main.log`) |
| `--phred` | Export per-position Phred quality scores of raw reads to `outputs/00_phred/` |
| `--mock` | Generate a synthetic FASTQ library with `mock-fastq-generator` (`--mock-name`, `--mock-sequences`, `--mock-noise`, `--mock-score-noise`) |

## Method Overview

1. **Quality Profiling (`00_phred` & `00_quality_and_metrics`)**: Extracts
   per-position Phred scores across raw reads and plots mean ± SD quality
   profiles across samples (`00_phred_plot.R`).
2. **Trimming & Tolerant Quality Filtering (`01_trim`, `02_filter`)**:
   Trims reads to the region of interest (`left_limit=15`, `right_limit=110`,
   `min_length=80`) and retains reads with at most `tolerance - 1` positions
   below `min_phred_score=67` and no positions below `min_tolerance_phred_score=65`.
3. **Primer Extraction, Translation & Counting (`03_counts` & `01_abundance`)**:
   Extracts the 45 nt variable insert immediately downstream of the vector primer
   (`GCCGGCCATGGCG`), translates inserts into 15-mer peptides (incorporating
   `supE` amber suppression `TAG -> Q`, alongside amber-free counts), and builds
   cumulative abundance bars, positional amino-acid heatmaps, MSAs, and sequence logos.
4. **Phenotype-to-Genotype Mapping (`04_pheno_geno` & `02_pheno_geno`)**:
   Maps each translated peptide phenotype to its distinct DNA codon variants and
   compares observed genotype multiplicity against theoretical NNS (fully
   randomized) and DKS/NNS (rationally randomized) library expectations.
5. **Selection, Clustering & Retention Metrics (`05_selection` & `03_selection_and_clustering`)**:
   Tabulates top or user-supplied peptides across samples, constructs MSAs,
   sequence logos, and Hamming-distance phylogenetic trees, performs hierarchical
   clustering (`07_clustering.R`), and summarizes read retention across stages.
