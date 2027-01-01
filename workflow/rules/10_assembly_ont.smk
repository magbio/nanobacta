# Long-read assembly with Flye. If the reads show a gap in the assembly, Flye runs again with fewer reads.


wildcard_constraints:
    run="[12]",


# Reads for the second run: the best 80 % of the bases of the first run, usually 80x instead of 100x.
rule reduce_long_reads:
    input:
        reads=long_reads,
    output:
        reads=temp(f"{READ_DIR}/fewer_reads.fastq.gz"),
    log:
        f"{READ_DIR}/fewer_reads.log",
    conda:
        "../envs/filtlong.yaml"
    threads: 4
    shell:
        "filtlong --keep_percent 80 {input.reads:q} 2> {log:q} | pigz -p {threads} > {output.reads:q}"


def flye_reads(wildcards):
    if wildcards.run == "2":
        return rules.reduce_long_reads.output.reads
    return long_reads(wildcards) if callable(long_reads) else long_reads


# If the second run fails, it gives an empty assembly, and the first one is used.
rule run_flye_assembly:
    input:
        reads=flye_reads,
    output:
        flye_dir=directory(f"{FLYE_DIR}/run_{{run}}"),
    log:
        f"{FLYE_DIR}/run_{{run}}.log",
    priority: 10
    conda:
        "../envs/flye.yaml"
    threads: 32
    params:
        args=config["flye_args"],
    shell:
        """
        flye {params.args} -t {threads} --nano-hq {input.reads:q} -o {output.flye_dir:q} &> {log:q} \
            || {{ [ {wildcards.run} = 2 ] && touch {output.flye_dir:q}/{{assembly.fasta,assembly_info.txt}}; }}
        """


# ------------------------------------------------------------
# Gaps: Flye can lose a few kilobases where it closes a circular contig. All reads across this point
# then contain sequence that the assembly lacks.
# ------------------------------------------------------------
# Here, the contigs start at the opposite side, so that the reads show whether the end and the start of a
# contig belong together.
rule move_closing_point:
    input:
        flye_dir=rules.run_flye_assembly.output.flye_dir,
    output:
        fasta=temp(f"{FLYE_DIR}/run_{{run}}_moved.fasta"),
    log:
        f"{FLYE_DIR}/logs/move_closing_point_{{run}}.log",
    conda:
        "../envs/tables.yaml"
    shell:
        r"""
        seqkit fx2tab {input.flye_dir:q}/assembly.fasta 2> {log:q} \
            | awk -F '\t' '{{
                half = int(length($2) / 2)
                print ">" $1; print substr($2, half + 1) substr($2, 1, half)
            }}' > {output.fasta:q} 2>> {log:q}
        """


rule map_reads_to_flye_assembly:
    input:
        fasta=rules.move_closing_point.output.fasta,
        reads=long_reads,
    output:
        paf=temp(f"{FLYE_DIR}/run_{{run}}_reads.paf"),
    log:
        f"{FLYE_DIR}/logs/map_reads_{{run}}.log",
    conda:
        "../envs/mapping.yaml"
    threads: 16
    shell:
        "minimap2 -c -x map-ont --secondary=no -t {threads} {input.fasta:q} {input.reads:q} "
        "> {output.paf:q} 2> {log:q}"


# A gap is a place where at least half of the reads, and at least 5, differ from the assembly by 50 bp or more.
checkpoint find_assembly_gaps:
    input:
        flye_dir=rules.run_flye_assembly.output.flye_dir,
        paf=rules.map_reads_to_flye_assembly.output.paf,
        script=workflow.source_path("../scripts/find_assembly_gaps.py"),
    output:
        table=f"{FLYE_DIR}/run_{{run}}_gaps.tsv",
        circles=f"{FLYE_DIR}/run_{{run}}_circular_contigs.tsv",
    log:
        f"{FLYE_DIR}/logs/find_assembly_gaps_{{run}}.log",
    conda:
        "../envs/flye.yaml"
    params:
        min_size=50,
        min_reads=5,
        min_share=0.5,
    shell:
        "python {input.script:q} --paf {input.paf:q} --info {input.flye_dir:q}/assembly_info.txt "
        "--min-size {params.min_size} --min-reads {params.min_reads} --min-share {params.min_share} "
        "--circles {output.circles:q} > {output.table:q} 2> {log:q}"


def flye_runs(files):
    """Return an input function that lists these files of the first run, and of the second one if it is needed."""

    def of_sample(wildcards):
        first = checkpoints.find_assembly_gaps.get(sample=wildcards.sample, run=1)
        runs = [1, 2] if read_table(first.output.table) else [1]
        return expand(files, sample=wildcards.sample, run=runs)

    return of_sample


rule select_flye_run:
    input:
        runs=flye_runs(rules.run_flye_assembly.output.flye_dir),
        gaps=flye_runs(rules.find_assembly_gaps.output.table),
        circles=flye_runs(rules.find_assembly_gaps.output.circles),
        script=workflow.source_path("../scripts/select_flye_run.py"),
    output:
        fasta=f"{FLYE_DIR}/flye_assembly.fasta",
        info=f"{FLYE_DIR}/assembly_info.txt",
        graph=f"{FLYE_DIR}/assembly_graph.gfa",
        flye_log=f"{FLYE_DIR}/flye.log",
        gaps=f"{FLYE_DIR}/assembly_gaps.tsv",
        circles=f"{FLYE_DIR}/circular_contigs.tsv",
        runs=f"{FLYE_DIR}/flye_runs.tsv",
    log:
        f"{FLYE_DIR}/logs/select_flye_run.log",
    conda:
        "../envs/flye.yaml"
    params:
        outdir=lambda wildcards, output: os.path.dirname(output.fasta),
    shell:
        "python {input.script:q} --runs {input.runs:q} --gaps {input.gaps:q} --circles {input.circles:q} "
        "--outdir {params.outdir:q} 2> {log:q}"
