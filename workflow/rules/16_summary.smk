# Summary tables of the final assemblies.


rule sample_list:
    output:
        table=f"{ALL_DIR}/sample_names.txt",
    log:
        f"{ALL_DIR}/logs/sample_list.log",
    params:
        samples=list(SAMPLES),
    shell:
        r"printf '%s\n' Sample {params.samples:q} > {output.table:q} 2> {log:q}"


# ------------------------------------------------------------
# One row per contig: coverage, length, GC content and circularity
# ------------------------------------------------------------
rule stats_contig:
    input:
        fasta=rules.final_assembly.output.fasta,
    output:
        table=temp(f"{QUALITY_DIR}/contig_stats.tsv"),
    log:
        f"{QUALITY_DIR}/stats_contig.log",
    conda:
        "../envs/tables.yaml"
    shell:
        r"""
        {{
            printf 'contig_nr\tlength\tGC\n'
            seqkit fx2tab --name --only-id --length --gc {input.fasta:q}
        }} > {output.table:q} 2> {log:q}
        """


rule circular_contigs:
    input:
        info=rules.copy_flye_data.output.info,
    output:
        table=temp(f"{QUALITY_DIR}/contig_circularity.tsv"),
    log:
        f"{QUALITY_DIR}/circular_contigs.log",
    shell:
        r"""
        awk -F '\t' -v OFS='\t' '{{print (NR == 1 ? "contig_nr" : $1), $4}}' \
            {input.info:q} > {output.table:q} 2> {log:q}
        """


# Lists only the contigs of the final assembly.
rule contig_table:
    input:
        coverage=rules.calculate_coverage.output.contigs,
        stats=rules.stats_contig.output.table,
        circularity=rules.circular_contigs.output.table,
    output:
        table=f"{QUALITY_DIR}/coverage_per_contig.tsv",
    log:
        f"{QUALITY_DIR}/contig_table.log",
    conda:
        "../envs/tables.yaml"
    shell:
        "csvtk join -t -f contig_nr {input.coverage:q} {input.stats:q} {input.circularity:q} "
        "-o {output.table:q} 2> {log:q}"


rule collect_contig_tables:
    input:
        expand(rules.contig_table.output.table, sample=SAMPLES),
    output:
        tsv=f"{ALL_DIR}/coverage_per_contig.tsv",
        excel=f"{ALL_DIR}/coverage_per_contig.xlsx",
    log:
        f"{ALL_DIR}/logs/collect_contig_tables.log",
    conda:
        "../envs/tables.yaml"
    shell:
        """
        csvtk concat -t {input:q} -o {output.tsv:q} 2> {log:q}
        csvtk csv2xlsx -t --format-numbers {output.tsv:q} -o {output.excel:q} 2>> {log:q}
        """


# ------------------------------------------------------------
# One row per sample: assembly statistics and mean coverage
# ------------------------------------------------------------
rule collect_coverage_per_sample:
    input:
        expand(rules.calculate_coverage.output.sample, sample=SAMPLES),
    output:
        table=temp(f"{ALL_DIR}/coverage_per_sample.tsv"),
    log:
        f"{ALL_DIR}/logs/collect_coverage_per_sample.log",
    shell:
        r"""
        {{
            printf 'sample\tmean_coverage\n'
            cat {input:q}
        }} > {output.table:q} 2> {log:q}
        """


rule fasta_stats:
    input:
        expand(rules.final_assembly.output.fasta, sample=SAMPLES),
    output:
        table=temp(f"{ALL_DIR}/assemblies_stats.tab"),
    log:
        f"{ALL_DIR}/logs/fasta_stats.log",
    conda:
        "../envs/tables.yaml"
    threads: 2
    shell:
        "seqkit stats --all --basename --skip-err --tabular --threads {threads} {input:q} "
        "--out-file {output.table:q} 2> {log:q}"


# Columns are selected by name, because their positions differ between SeqKit versions.
rule join_fasta_stats_with_coverage:
    input:
        stats=rules.fasta_stats.output.table,
        coverage=rules.collect_coverage_per_sample.output.table,
    output:
        tsv=f"{ALL_DIR}/assemblies_stats.tsv",
        excel=f"{ALL_DIR}/assemblies_stats.xlsx",
    log:
        f"{ALL_DIR}/logs/join_fasta_stats_with_coverage.log",
    conda:
        "../envs/tables.yaml"
    params:
        columns="file,num_seqs,sum_len,min_len,avg_len,max_len,sum_gap,N50,GC(%)",
    shell:
        r"""
        {{
            csvtk cut -t -f {params.columns:q} {input.stats:q} \
                | csvtk replace -t -f file -p '\.fasta$' -r '' \
                | csvtk rename -t -f file -n sample \
                | csvtk join -t --left-join -f sample - {input.coverage:q} -o {output.tsv:q}
            csvtk csv2xlsx -t --format-numbers {output.tsv:q} -o {output.excel:q}
        }} 2> {log:q}
        """


TARGETS += rules.sample_list.output
TARGETS += rules.collect_contig_tables.output
TARGETS += rules.join_fasta_stats_with_coverage.output
