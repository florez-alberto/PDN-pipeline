import argparse
import csv
import logging
import os
import sys
import utils_ngs


def setup_logging(log_file):
    log_dir = os.path.dirname(os.path.abspath(log_file))
    if log_dir:
        os.makedirs(log_dir, exist_ok=True)

    logger = logging.getLogger("annex1")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False

    file_handler = logging.FileHandler(log_file, mode="a", encoding="utf-8")
    file_handler.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    logger.addHandler(file_handler)

    stream_handler = logging.StreamHandler(sys.stdout)
    stream_handler.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(stream_handler)

    return logger


def main():
    parser = argparse.ArgumentParser(
        description="NGS pipeline: trim, filter, count and phenoTogeno analysis of fastq files"
    )
    parser.add_argument(
        "--path",
        default=".",
        help="Base directory containing NGS_input/ and output/ when --input-dir / --output-dir are not set (default: current directory)",
    )
    parser.add_argument(
        "--input-dir",
        default=None,
        help="Directory containing input .fastq / .fastq.gz files (default: <path>/NGS_input)",
    )
    parser.add_argument(
        "--output-dir",
        default=None,
        help="Base directory where outputs/ and figures/ are written (default: <path>/output)",
    )
    parser.add_argument(
        "--log-file",
        default=None,
        help="Path to pipeline log file (default: <output-dir>/outputs/logs/main.log)",
    )
    parser.add_argument(
        "--mock",
        action="store_true",
        help="Generate a mock fastq input file with mock-fastq-generator before processing",
    )
    parser.add_argument(
        "--mock-name",
        default="mock_sample.fastq",
        help="File name of the generated mock fastq inside input-dir (.gz suffix writes a compressed file)",
    )
    parser.add_argument(
        "--mock-sequences",
        type=int,
        default=100,
        help="Number of mock reads to generate",
    )
    parser.add_argument(
        "--mock-noise",
        type=float,
        default=0.0,
        help="Per-base mutation rate of the mock reads (mock-fastq-generator noise_level). Keep near 0 so the primer survives clean_sequences; e.g. 0.01 for realistic mutations",
    )
    parser.add_argument(
        "--mock-score-noise",
        type=float,
        default=0.0,
        help="Std-dev of additive Gaussian noise on the mock phred scores (phred units), e.g. 2.0",
    )
    parser.add_argument(
        "--phred",
        action="store_true",
        help="Also export per-position phred scores of the raw inputs to <output-dir>/outputs/00_phred/",
    )
    args = parser.parse_args()

    input_dir = args.input_dir if args.input_dir is not None else os.path.join(args.path, "NGS_input")
    output_base = args.output_dir if args.output_dir is not None else os.path.join(args.path, "output")
    outputs_dir = os.path.join(output_base, "outputs")
    figures_dir = os.path.join(output_base, "figures")
    log_file = args.log_file if args.log_file is not None else os.path.join(outputs_dir, "logs", "main.log")

    step_dirs = ["01_trim", "02_filter", "03_counts", "04_pheno_geno"]
    if args.phred:
        step_dirs.insert(0, "00_phred")
    for directory in step_dirs:
        os.makedirs(os.path.join(outputs_dir, directory), exist_ok=True)
    os.makedirs(figures_dir, exist_ok=True)

    logger = setup_logging(log_file)
    logger.info("============================================================")
    logger.info("Starting annex1 NGS pipeline")
    logger.info(f"Input directory : {os.path.abspath(input_dir)}")
    logger.info(f"Outputs dir     : {os.path.abspath(outputs_dir)}")
    logger.info(f"Figures dir     : {os.path.abspath(figures_dir)}")
    logger.info(f"Log file        : {os.path.abspath(log_file)}")

    if args.mock:
        os.makedirs(input_dir, exist_ok=True)
        mock_path = os.path.join(input_dir, args.mock_name)
        logger.info(
            f"Generating mock FASTQ: {mock_path} "
            f"(sequences={args.mock_sequences}, noise={args.mock_noise}, score_noise={args.mock_score_noise})"
        )
        utils_ngs.generate_mock_fastq(
            mock_path,
            number_of_sequences=args.mock_sequences,
            noise_level=args.mock_noise,
            score_noise=args.mock_score_noise,
            templates=utils_ngs.SYNTHETIC_LIBRARY_A,
        )

    if not os.path.isdir(input_dir):
        logger.error(f"Input directory does not exist: {input_dir}")
        sys.exit(1)

    list_of_files = sorted(
        file for file in os.listdir(input_dir)
        if file.endswith(".fastq") or file.endswith(".fastq.gz")
    )
    logger.info(f"Input FASTQ files: {list_of_files}")

    if not list_of_files:
        logger.warning(f"No .fastq or .fastq.gz files found in {input_dir}")
        return

    metrics = []
    for file in list_of_files:
        base = file[:-9] if file.endswith(".fastq.gz") else file[:-6]
        logger.info(".............................")
        logger.info(".............................")
        logger.info(f"Processing sample: {file}")

        raw_path = os.path.join(input_dir, file)
        if args.phred:
            # Export per-position Phred quality scores of raw reads
            utils_ngs.export_phred_score_per_position(
                raw_path,
                os.path.join(outputs_dir, "00_phred", base + "_phred.csv"),
            )

        # Trim reads to the region of interest
        trimmed_path = os.path.join(outputs_dir, "01_trim", base + "_trimmed.fastq")
        utils_ngs.trim(raw_path, trimmed_path, left_limit=15, right_limit=110, min_length=80)

        # Quality filtering with per-read low-quality base tolerance
        filtered_path = os.path.join(outputs_dir, "02_filter", base + "_filtered.fastq")
        filt = utils_ngs.filterer_tolerant2(
            trimmed_path,
            filtered_path,
            tolerance=1,
            min_phred_score=67,
            min_tolerance_phred_score=65,
        )

        # Primer extraction, translation, and DNA/protein sequence counting
        NGS_sequences = utils_ngs.read_fastq_file(filtered_path)
        NGS_clean_seqs = utils_ngs.clean_sequences(NGS_sequences, primer_sequence="GCCGGCCATGGCG")

        utils_ngs.export_unique_count_of_DNA_sequences(
            NGS_clean_seqs,
            os.path.join(outputs_dir, "03_counts", base + "_count.csv"),
        )

        DNA_unique_count_of_sequences = utils_ngs.find_unique_count_of_DNA_sequences(NGS_clean_seqs)
        NGS_unique_count_of_sequences = utils_ngs.find_unique_count_of_protein_sequences(NGS_clean_seqs)

        utils_ngs.export_unique_count_of_protein_sequences(
            NGS_clean_seqs,
            os.path.join(outputs_dir, "03_counts", base + "_count_protein.csv"),
        )

        logger.info("The amount of " + file + " DNA clean sequences is " + str(sum(DNA_unique_count_of_sequences.values())))
        logger.info("The amount of unique " + file + " DNA sequences is " + str(len(DNA_unique_count_of_sequences)))
        logger.info("The amount of " + file + " Protein clean sequences is " + str(sum(NGS_unique_count_of_sequences.values())))
        logger.info("The amount of unique " + file + " protein sequences is " + str(len(NGS_unique_count_of_sequences)))
        logger.info(".............................")

        # TAG (amber-suppressed) sequence counts
        DNA_unique_count_of_sequences_no_TAG = utils_ngs.find_unique_count_of_DNA_sequences_with_no_TAG(NGS_clean_seqs)
        NGS_unique_count_of_sequences_TAG = utils_ngs.find_unique_count_of_protein_sequences_TAG(NGS_clean_seqs)

        utils_ngs.export_unique_count_of_no_TAG_protein_sequences(
            NGS_clean_seqs,
            os.path.join(outputs_dir, "03_counts", base + "_count_TAG_protein.csv"),
        )

        logger.info("The amount of " + file + " DNA TAG clean sequences is " + str(sum(DNA_unique_count_of_sequences_no_TAG.values())))
        logger.info("The amount of unique " + file + " DNA TAG sequences is " + str(len(DNA_unique_count_of_sequences_no_TAG)))
        logger.info("The amount of " + file + " Protein TAG clean sequences is " + str(sum(NGS_unique_count_of_sequences_TAG.values())))
        logger.info("The amount of unique " + file + " TAG protein sequences is " + str(len(NGS_unique_count_of_sequences_TAG)))

        # Phenotype-to-genotype mapping and codon diversity ranking
        phenoToGeno = utils_ngs.translate_NGS_clean_seqs_for_phenoGeno(NGS_clean_seqs)
        pheno_filtered = utils_ngs.filter_sequences_for_phenoGeno(phenoToGeno, min_count=2)
        (NGS_unique_count, NGS_PhenoGeno) = utils_ngs.sort_unique_count_and_make_pehoGeno(pheno_filtered)
        ranked = utils_ngs.rank_and_give_positional_info_PhenoGeno(NGS_PhenoGeno, file)
        utils_ngs.export_phenoGeno_ranked(
            ranked,
            os.path.join(outputs_dir, "04_pheno_geno", base + "_phenoGenoDF_Combinations.csv"),
        )
        utils_ngs.export_phenoGeno(
            NGS_PhenoGeno,
            os.path.join(outputs_dir, "04_pheno_geno", base + "_phenoGeno.csv"),
        )
        logger.info(".............................")

        # Collect per-sample metrics for metrics_summary.csv (consumed by R/08 and R/09)
        metrics.append({
            "sample": base,
            "raw_reads": filt["raw_total"],
            "raw_unique": filt["raw_unique"],
            "filtered_reads": filt["filtered_total"],
            "filtered_unique": filt["filtered_unique"],
            "primer_reads": sum(DNA_unique_count_of_sequences.values()),
            "primer_unique": len(DNA_unique_count_of_sequences),
            "protein_reads": sum(NGS_unique_count_of_sequences.values()),
            "protein_unique": len(NGS_unique_count_of_sequences),
            "tag_dna_reads": sum(DNA_unique_count_of_sequences_no_TAG.values()),
            "tag_dna_unique": len(DNA_unique_count_of_sequences_no_TAG),
            "tag_protein_reads": sum(NGS_unique_count_of_sequences_TAG.values()),
            "tag_protein_unique": len(NGS_unique_count_of_sequences_TAG),
        })

    if metrics:
        metrics_file = os.path.join(outputs_dir, "metrics_summary.csv")
        with open(metrics_file, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(metrics[0].keys()))
            writer.writeheader()
            writer.writerows(metrics)
        logger.info("Wrote metrics summary: " + metrics_file)


if __name__ == "__main__":
    main()
