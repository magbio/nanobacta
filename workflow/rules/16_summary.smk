# Summary tables of the final assemblies.


rule sample_list:
    output:
        table=f"{ALL_DIR}/sample_names.txt",
    params:
        samples=list(SAMPLES),
    shell:
        r"printf '%s\n' Sample {params.samples:q} > {output.table:q}"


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
        circles=rules.select_flye_run.output.circles,
    output:
        table=temp(f"{QUALITY_DIR}/contig_circularity.tsv"),
    log:
        f"{QUALITY_DIR}/circular_contigs.log",
    shell:
        r"""
        awk -v OFS='\t' 'NR == 1 {{print "contig_nr", "circ."; next}} {{print $1, $NF}}' {input.circles:q} \
            > {output.table:q} 2> {log:q}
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
    conda:
        "../envs/tables.yaml"
    shell:
        "csvtk concat -t {input:q} -o {output.tsv:q}"


# ------------------------------------------------------------
# One row per sample: assembly statistics and mean coverage
# ------------------------------------------------------------
rule collect_coverage_per_sample:
    input:
        expand(rules.calculate_coverage.output.sample, sample=SAMPLES),
    output:
        table=temp(f"{ALL_DIR}/coverage_per_sample.tsv"),
    shell:
        r"""
        {{
            printf 'sample\tmean_coverage\n'
            cat {input:q}
        }} > {output.table:q}
        """


rule fasta_stats:
    input:
        expand(rules.final_assembly.output.fasta, sample=SAMPLES),
    output:
        table=temp(f"{ALL_DIR}/assemblies_stats.tab"),
    conda:
        "../envs/tables.yaml"
    threads: 2
    shell:
        "seqkit stats --quiet --all --basename --skip-err --tabular --threads {threads} {input:q} "
        "--out-file {output.table:q}"


# ------------------------------------------------------------
# One row per sample: status, warnings and the most important values
# ------------------------------------------------------------
# Aligns the contigs with each other and with themselves. Flye can assemble a small plasmid as two or more
# copies in a row. Such a contig matches itself at another position.
rule compare_contigs:
    input:
        fasta=rules.final_assembly.output.fasta,
    output:
        paf=temp(f"{QUALITY_DIR}/compared_contigs.paf"),
    log:
        f"{QUALITY_DIR}/compare_contigs.log",
    conda:
        "../envs/mapping.yaml"
    threads: 2
    shell:
        "minimap2 -c -D -P -k 19 -w 10 -m 100 -t {threads} {input.fasta:q} {input.fasta:q} > {output.paf:q} 2> {log:q}"


# The genome size and the read statistics are included if they are known or needed for the workflow anyway.
rule assembly_status:
    input:
        contigs=rules.contig_table.output.table,
        coverage=rules.calculate_coverage.output.sample,
        runs=rules.select_flye_run.output.runs,
        gaps=rules.select_flye_run.output.gaps,
        copies=rules.compare_contigs.output.paf,
        medaka=(
            rules.check_medaka_changes.output.table
            if config["LONG_READ_POLISH"]
            else []
        ),
        genome_size=lambda wildcards: (
            rules.estimate_genome_size.output.size
            if NEEDS_GENOME_SIZE or GENOME_SIZES[wildcards.sample]
            else []
        ),
        read_stats=rules.run_nanoq.output.stats if config["READ_QUALITY"] else [],
        script=workflow.source_path("../scripts/assembly_status.py"),
    output:
        table=f"{QUALITY_DIR}/assembly_status.tsv",
    log:
        f"{QUALITY_DIR}/assembly_status.log",
    conda:
        "../envs/flye.yaml"
    params:
        nanopore=lambda wildcards: os.path.abspath(raw_long_reads(wildcards)),
        medaka=lambda wildcards, input: option("--medaka", input.medaka),
        genome_size=lambda wildcards, input: option("--genome-size", input.genome_size),
        read_stats=lambda wildcards, input: option("--read-stats", input.read_stats),
        plassembler="--plassembler" if config["assemble_plasmids"] else "",
    shell:
        "python {input.script:q} --sample {wildcards.sample:q} --nanopore {params.nanopore:q} "
        "--contigs {input.contigs:q} --coverage {input.coverage:q} --runs {input.runs:q} --gaps {input.gaps:q} "
        "--copies {input.copies:q} {params.plassembler} {params.medaka:q} {params.genome_size:q} "
        "{params.read_stats:q} > {output.table:q} 2> {log:q}"


rule collect_assembly_status:
    input:
        expand(rules.assembly_status.output.table, sample=SAMPLES),
    output:
        tsv=f"{ALL_DIR}/assembly_status.tsv",
    conda:
        "../envs/tables.yaml"
    shell:
        "csvtk concat -t {input:q} -o {output.tsv:q}"


# Sample sheet to assemble the samples with an issue again with autocycler-smk.
rule samples_for_autocycler:
    input:
        status=rules.collect_assembly_status.output.tsv,
    output:
        csv=f"{ALL_DIR}/samples_for_autocycler.csv",
    conda:
        "../envs/tables.yaml"
    shell:
        """
        csvtk grep -t -f status -p ISSUE {input.status:q} \
            | csvtk cut -t -f sample,nanopore \
            | csvtk tab2csv -o {output.csv:q}
        """


# Columns are selected by name, because their positions differ between SeqKit versions.
rule join_fasta_stats_with_coverage:
    input:
        stats=rules.fasta_stats.output.table,
        coverage=rules.collect_coverage_per_sample.output.table,
    output:
        tsv=f"{ALL_DIR}/assemblies_stats.tsv",
    conda:
        "../envs/tables.yaml"
    params:
        columns="file,num_seqs,sum_len,min_len,avg_len,max_len,sum_gap,N50,GC(%)",
    shell:
        r"""
        csvtk cut -t -f {params.columns:q} {input.stats:q} \
            | csvtk replace -t -f file -p '\.fasta$' -r '' \
            | csvtk rename -t -f file -n sample \
            | csvtk join -t --left-join -f sample - {input.coverage:q} -o {output.tsv:q}
        """


# ------------------------------------------------------------
# Corrections of Medaka: all changed regions, and one row per sample
# ------------------------------------------------------------
# Lists only the contigs of the final assembly. The table of each sample has a header, so a new header is
# the start of the next sample.
rule collect_medaka_changes:
    input:
        contigs=rules.collect_contig_tables.output.tsv,
        changes=expand(rules.check_medaka_changes.output.table, sample=SAMPLES),
    output:
        table=f"{ALL_DIR}/medaka_changes.tsv",
    params:
        samples=" ".join(SAMPLES),
    shell:
        r"""
        awk -F '\t' -v OFS='\t' -v samples={params.samples:q} '
            BEGIN {{split(samples, name, " ")}}
            NR == FNR {{final[$1, $2]; next}}
            FNR == 1 {{if (++file == 1) print "sample", $0; next}}
            (name[file], $1) in final {{print name[file], $0}}' \
            {input.contigs:q} {input.changes:q} > {output.table:q}
        """


# Starts from the list of samples, so that samples without changes have a row as well.
rule summarize_medaka_changes:
    input:
        samples=rules.sample_list.output.table,
        changes=rules.collect_medaka_changes.output.table,
    output:
        table=f"{ALL_DIR}/medaka_summary.tsv",
    shell:
        r"""
        awk -F '\t' -v OFS='\t' '
            NR == FNR {{if (FNR > 1) name[++n] = $1; next}}
            FNR == 1 {{for (i = 1; i <= NF; i++) column[$i] = i; next}}
            {{
                regions[$1]++
                substitutions[$1] += $column["substitutions"]
                insertions[$1] += $column["insertions"]
                deletions[$1] += $column["deletions"]
                left_out[$1] += $column["left_out_bp"]
                warnings[$1] += ($column["warning"] == "yes")
                if ($column["largest_indel_bp"] + 0 > largest[$1]) largest[$1] = $column["largest_indel_bp"] + 0
            }}
            END {{
                print "sample", "substitutions", "insertions", "deletions", "largest_indel_bp", "left_out_bp", \
                    "changed_regions", "warning_regions"
                for (i = 1; i <= n; i++) {{
                    s = name[i]
                    print s, substitutions[s] + 0, insertions[s] + 0, deletions[s] + 0, largest[s] + 0, \
                        left_out[s] + 0, regions[s] + 0, warnings[s] + 0
                }}
            }}' {input.samples:q} {input.changes:q} > {output.table:q}
        """


# ------------------------------------------------------------
# One Excel file with all tables. Each sheet has the name of its table
# ------------------------------------------------------------
rule excel_file:
    input:
        tables=[
            rules.collect_assembly_status.output.tsv,
            rules.join_fasta_stats_with_coverage.output.tsv,
            rules.collect_contig_tables.output.tsv,
            *([rules.collect_nanoq.output.tsv] if config["READ_QUALITY"] else []),
            *(
                [
                    rules.summarize_medaka_changes.output.table,
                    rules.collect_medaka_changes.output.table,
                ]
                if config["LONG_READ_POLISH"]
                else []
            ),
            *(
                [rules.summary_plassembler.output.table]
                if config["assemble_plasmids"]
                else []
            ),
        ],
        script=workflow.source_path("../scripts/write_excel.py"),
    output:
        excel=f"{ALL_DIR}/nanobacta_summary.xlsx",
    conda:
        "../envs/excel.yaml"
    shell:
        "python {input.script:q} {input.tables:q} -o {output.excel:q}"


TARGETS += rules.sample_list.output
TARGETS += rules.collect_contig_tables.output
TARGETS += rules.collect_assembly_status.output
TARGETS += rules.join_fasta_stats_with_coverage.output
TARGETS += rules.samples_for_autocycler.output
TARGETS += rules.excel_file.output
