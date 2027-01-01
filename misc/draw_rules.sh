#!/usr/bin/env bash
# Draws the diagrams of the rules: misc/snakevision_long_reads and misc/snakevision_hybrid (.svg and .png).
# Usage, from the main folder: bash misc/draw_rules.sh
set -euo pipefail
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

for type in long_reads hybrid; do
    folder=$work/$type
    sample=$folder/results/2_results_per_sample/test_01
    mkdir -p "$folder/config" "$sample/1_quality_ont_reads"
    cp -r .test/reads "$folder"
    row=nanopore,reads/test_01.fastq.gz,,
    [ $type = long_reads ] || row=hybrid,reads/test_01.fastq.gz,reads/test_01_R1.fastq.gz,reads/test_01_R2.fastq.gz
    printf 'sample,data_type,nanopore,illumina_read1,illumina_read2\ntest_01,%s\n' "$row" > "$folder/samples.csv"
    printf 'samples: samples.csv\npolypolish_iteration: 1\n' > "$folder/config/config.yaml"

    # Snakemake shows the second Flye run only if the first one is finished and has a gap. The files must be
    # created in this order.
    touch "$sample/1_quality_ont_reads/genome_size.txt"
    touch "$sample/1_quality_ont_reads/trimmed.fastq.gz"
    mkdir -p "$sample/2_flye_assembly_ont/run_1"
    printf 'contig\ncontig_1\n' > "$sample/2_flye_assembly_ont/run_1_gaps.tsv"
    touch "$sample/2_flye_assembly_ont/run_1_circular_contigs.tsv"

    pixi run snakemake --snakefile workflow/Snakefile --directory "$folder" --rerun-triggers mtime \
        --rulegraph dot > "$folder/rules.dot"
    pixi run -e figures snakevision --output "misc/snakevision_$type.svg" \
        --skip-rules all sample_list $(grep -oE '[a-z0-9]+_version' "$folder/rules.dot" | sort -u) -- "$folder/rules.dot"
    pixi run -e figures rsvg-convert -w 1050 --background-color white "misc/snakevision_$type.svg" \
        -o "misc/snakevision_$type.png"
done
