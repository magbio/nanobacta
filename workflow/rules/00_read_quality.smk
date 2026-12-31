# Read statistics, adapter trimming, subsampling and filtering.


# Statistics of the raw long reads.
rule run_nanoq:
    input:
        reads=raw_long_reads,
    output:
        stats=f"{READ_DIR}/fastq_stats.tsv",
    log:
        f"{READ_DIR}/nanoq.log",
    conda:
        "../envs/nanoq.yaml"
    shell:
        r"""
        nanoq --header --stats --input {input.reads:q} 2> {log:q} \
            | awk -v OFS='\t' '{{$1 = $1; print (NR == 1 ? "sample" : "{wildcards.sample}"), $0}}' \
            > {output.stats:q}
        """


rule collect_nanoq:
    input:
        expand(rules.run_nanoq.output.stats, sample=SAMPLES),
    output:
        tsv=f"{ALL_DIR}/ont_reads_stats.tsv",
        excel=f"{ALL_DIR}/ont_reads_stats.xlsx",
    log:
        f"{ALL_DIR}/logs/collect_nanoq.log",
    conda:
        "../envs/tables.yaml"
    shell:
        """
        csvtk concat -t {input:q} -o {output.tsv:q} 2> {log:q}
        csvtk csv2xlsx -t --format-numbers {output.tsv:q} -o {output.excel:q} 2>> {log:q}
        """


# ------------------------------------------------------------
# Genome size: the given value, or an estimate from the overlaps of the raw long reads
# ------------------------------------------------------------
rule write_genome_size:
    output:
        size=f"{READ_DIR}/genome_size.txt",
    log:
        f"{READ_DIR}/genome_size.log",
    wildcard_constraints:
        sample=one_of(name for name, size in GENOME_SIZES.items() if size),
    params:
        size=lambda wildcards: GENOME_SIZES[wildcards.sample],
    shell:
        "echo {params.size} > {output.size:q} 2> {log:q}"


# LRGE compares 2500 with 5000 random reads. This is half of its default, and takes half of the time.
rule estimate_genome_size:
    input:
        reads=raw_long_reads,
    output:
        size=f"{READ_DIR}/genome_size.txt",
    log:
        f"{READ_DIR}/genome_size.log",
    wildcard_constraints:
        sample=one_of(name for name, size in GENOME_SIZES.items() if not size),
    conda:
        "../envs/lrge.yaml"
    threads: 8
    params:
        message=lambda wildcards: (
            f"LRGE could not estimate the genome size of {wildcards.sample}. "
            "Give the size with --genome_size or in the sample sheet, for example 5m"
        ),
    shell:
        """
        lrge -t {threads} -T 5000 -Q 2500 -s 1 -o {output.size:q} {input.reads:q} 2> {log:q} \
            || {{ echo {params.message:q} | tee -a {log:q} >&2; exit 1; }}
        """


# ------------------------------------------------------------
# Long reads: Rasusa, Filtlong and Porechop_ABI, in this order. Each step is optional.
# Only the reads that are used for the assembly are kept.
# ------------------------------------------------------------
# Also selects the reads for Plassembler.
rule run_rasusa:
    input:
        reads=raw_long_reads,
        genome_size=rules.estimate_genome_size.output.size if RASUSA_NEEDS_SIZE else [],
    output:
        reads=(
            f"{READ_DIR}/subsampled.fastq.gz"
            if USE_RASUSA and not (USE_FILTLONG or USE_PORECHOP)
            else temp(f"{READ_DIR}/subsampled.fastq.gz")
        ),
    log:
        f"{READ_DIR}/rasusa.log",
    conda:
        "../envs/rasusa.yaml"
    params:
        args=config["rasusa_args"],
    shell:
        "rasusa reads "
        + (
            '--genome-size "$(cat {input.genome_size:q})" '
            if RASUSA_NEEDS_SIZE
            else ""
        )
        + "{params.args} -o {output.reads:q} {input.reads:q} 2> {log:q}"


# Keeps the best reads up to 100x of the genome size, unless filtlong_args sets another target.
rule run_filtlong:
    input:
        reads=rules.run_rasusa.output.reads if USE_RASUSA else raw_long_reads,
        genome_size=(
            rules.estimate_genome_size.output.size if FILTLONG_NEEDS_SIZE else []
        ),
    output:
        reads=(
            temp(f"{READ_DIR}/filtered.fastq.gz")
            if USE_PORECHOP
            else f"{READ_DIR}/filtered.fastq.gz"
        ),
    log:
        f"{READ_DIR}/filtlong.log",
    conda:
        "../envs/filtlong.yaml"
    threads: 4
    params:
        args=config["filtlong_args"],
    shell:
        "filtlong "
        + (
            "--target_bases $((100 * $(cat {input.genome_size:q}))) "
            if FILTLONG_NEEDS_SIZE
            else ""
        )
        + "{params.args} {input.reads:q} 2> {log:q} | pigz -p {threads} > {output.reads:q}"


# Reads before adapter trimming.
if USE_FILTLONG:
    selected_long_reads = rules.run_filtlong.output.reads
elif USE_RASUSA:
    selected_long_reads = rules.run_rasusa.output.reads
else:
    selected_long_reads = raw_long_reads


# Porechop can give both parts of a split read the same name. SeqKit makes the names unique.
# https://github.com/bonsai-team/Porechop_ABI/issues/25
rule run_porechop:
    input:
        reads=selected_long_reads,
    output:
        reads=f"{READ_DIR}/trimmed.fastq.gz",
    log:
        f"{READ_DIR}/porechop.log",
    conda:
        "../envs/porechop.yaml"
    threads: 16
    params:
        args=config["porechop_args"],
    shell:
        """
        {{
            porechop_abi -t {threads} -i {input.reads:q} {params.args} \
                | seqkit rename --id-regexp '^([^[:space:]]+)' -o {output.reads:q}
        }} 2> {log:q}
        """


# Reads used for the assembly, long-read polishing and coverage.
long_reads = rules.run_porechop.output.reads if USE_PORECHOP else selected_long_reads


# fastp detects the adapters of paired reads itself.
rule trim_short_reads:
    input:
        reads=raw_short_reads,
    output:
        r1=temp(f"{READ_DIR}/{{sample}}.1.fastq"),
        r2=temp(f"{READ_DIR}/{{sample}}.2.fastq"),
        html=f"{READ_DIR}/fastp.html",
        json=f"{READ_DIR}/fastp.json",
    log:
        f"{READ_DIR}/fastp.log",
    conda:
        "../envs/fastp.yaml"
    threads: 4
    shell:
        """
        fastp --thread {threads} \
            --detect_adapter_for_pe --correction --trim_poly_x --qualified_quality_phred 20 \
            --in1 {input.reads[0]:q} --in2 {input.reads[1]:q} \
            --out1 {output.r1:q} --out2 {output.r2:q} \
            --html {output.html:q} --json {output.json:q} 2> {log:q}
        """


if config["READ_QUALITY"]:
    TARGETS += rules.collect_nanoq.output
