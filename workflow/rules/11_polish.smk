# Polishing with long reads (Medaka) and short reads (Polypolish, Pypolca).


# ------------------------------------------------------------
# Long reads
# ------------------------------------------------------------
# Medaka downloads a model that is not part of its package when the model is first used. This is done
# once, before the samples are polished in parallel.
rule medaka_model:
    output:
        name=f"{ALL_DIR}/versions/medaka_model.txt",
    log:
        f"{ALL_DIR}/logs/medaka_model.log",
    conda:
        "../envs/medaka.yaml"
    params:
        model=config["medaka_model"],
    shell:
        """
        medaka tools download_models --models {params.model:q} &> {log:q}
        echo {params.model:q} > {output.name:q}
        """


# Medaka does not become faster with more than two threads, and runs on the CPU:
# https://github.com/nanoporetech/medaka#improving-parallelism
rule run_medaka_polish:
    input:
        fasta=draft_assembly,
        reads=long_reads,
        model=rules.medaka_model.output.name,
    output:
        work_dir=temp(directory(f"{POLISH_DIR}/medaka")),
        fasta=temp(f"{POLISH_DIR}/medaka_result.fasta"),
    log:
        f"{POLISH_DIR}/medaka.log",
    conda:
        "../envs/medaka.yaml"
    threads: 2
    params:
        model=config["medaka_model"],
    shell:
        """
        export CUDA_VISIBLE_DEVICES=""
        medaka_consensus -f -x -i {input.reads:q} -d {input.fasta:q} -o {output.work_dir:q} \
            -t {threads} -m {params.model:q} &> {log:q}
        cp {output.work_dir:q}/consensus.fasta {output.fasta:q}
        """


# Contigs can share repeats. Secondary alignments make sure that each contig is also aligned to its own
# unpolished version.
rule map_medaka_to_draft:
    input:
        draft=draft_assembly,
        fasta=rules.run_medaka_polish.output.fasta,
    output:
        paf=temp(f"{POLISH_DIR}/medaka_result.paf"),
    log:
        f"{POLISH_DIR}/logs/map_medaka_to_draft.log",
    conda:
        "../envs/mapping.yaml"
    threads: 2
    shell:
        "minimap2 -c -x asm5 --cs -N 50 -p 0.5 -t {threads} {input.draft:q} {input.fasta:q} "
        "> {output.paf:q} 2> {log:q}"


# Medaka corrects single errors. If the draft lacks a longer piece of sequence, Medaka often fills the gap
# with wrong sequence. Insertions of at least min_indel bases are therefore left out.
rule check_medaka_changes:
    input:
        draft=draft_assembly,
        fasta=rules.run_medaka_polish.output.fasta,
        paf=rules.map_medaka_to_draft.output.paf,
        script=workflow.source_path("../scripts/medaka_changes.py"),
    output:
        table=f"{POLISH_DIR}/medaka_changes.tsv",
        fasta=f"{POLISH_DIR}/assembly_medaka.fasta",
    log:
        f"{POLISH_DIR}/logs/check_medaka_changes.log",
    conda:
        "../envs/medaka.yaml"
    params:
        min_indel=50,
        min_changes=10,
    shell:
        "python {input.script:q} --draft {input.draft:q} --polished {input.fasta:q} --paf {input.paf:q} "
        "--min-indel {params.min_indel} --min-changes {params.min_changes} "
        "--corrected {output.fasta:q} > {output.table:q} 2> {log:q}"


long_read_result = (
    rules.check_medaka_changes.output.fasta
    if config["LONG_READ_POLISH"]
    else draft_assembly
)


# ------------------------------------------------------------
# Short reads
# ------------------------------------------------------------
wildcard_constraints:
    round=r"[1-9]\d*",


# Polypolish can run several rounds. Round 1 starts from the previous step of the workflow, and each
# further round starts from the result of the round before.
def polypolish_input(wildcards):
    previous = int(wildcards.round) - 1
    return (
        f"{POLISH_DIR}/polypolish/round_{previous}.fasta"
        if previous
        else long_read_result
    )


rule bwa_index:
    input:
        fasta=polypolish_input,
    output:
        index=temp(
            multiext(
                f"{POLISH_DIR}/polypolish/index_{{round}}",
                ".amb",
                ".ann",
                ".bwt",
                ".pac",
                ".sa",
            )
        ),
    log:
        f"{POLISH_DIR}/logs/bwa_index_{{round}}.log",
    conda:
        "../envs/polypolish.yaml"
    params:
        prefix=lambda wildcards, output: output.index[0].removesuffix(".amb"),
    shell:
        "bwa index -p {params.prefix:q} {input.fasta:q} 2> {log:q}"


# Polypolish needs all alignments of a read (-a), and separate files for R1 and R2.
rule bwa_map:
    input:
        index=rules.bwa_index.output.index,
        reads=f"{READ_DIR}/{{sample}}.{{read}}.fastq",
    output:
        sam=temp(f"{POLISH_DIR}/polypolish/round_{{round}}_r{{read}}.sam"),
    log:
        f"{POLISH_DIR}/logs/bwa_map_{{round}}_r{{read}}.log",
    wildcard_constraints:
        read="[12]",
    conda:
        "../envs/polypolish.yaml"
    threads: 16
    params:
        prefix=lambda wildcards, input: input.index[0].removesuffix(".amb"),
    shell:
        "bwa mem -a -t {threads} {params.prefix:q} {input.reads:q} > {output.sam:q} 2> {log:q}"


rule run_polypolish:
    input:
        fasta=polypolish_input,
        r1=f"{POLISH_DIR}/polypolish/round_{{round}}_r1.sam",
        r2=f"{POLISH_DIR}/polypolish/round_{{round}}_r2.sam",
    output:
        fasta=temp(f"{POLISH_DIR}/polypolish/round_{{round}}.fasta"),
    log:
        f"{POLISH_DIR}/logs/polypolish_{{round}}.log",
    conda:
        "../envs/polypolish.yaml"
    shell:
        "polypolish polish --careful {input.fasta:q} {input.r1:q} {input.r2:q} > {output.fasta:q} 2> {log:q}"


# Polypolish adds its name to the FASTA headers.
rule polypolish_assembly_rename:
    input:
        fasta=f"{POLISH_DIR}/polypolish/round_{config['polypolish_iteration']}.fasta",
    output:
        fasta=f"{POLISH_DIR}/assembly_polypolish.fasta",
    log:
        f"{POLISH_DIR}/logs/polypolish_assembly_rename.log",
    conda:
        "../envs/tables.yaml"
    shell:
        "seqkit replace -p ' polypolish' -r '' {input.fasta:q} -o {output.fasta:q} 2> {log:q}"


polypolish_result = (
    rules.polypolish_assembly_rename.output.fasta
    if USE_POLYPOLISH
    else long_read_result
)


rule polish_w_pypolca:
    input:
        fasta=polypolish_result,
        r1=rules.trim_short_reads.output.r1,
        r2=rules.trim_short_reads.output.r2,
    output:
        work_dir=temp(directory(f"{POLISH_DIR}/pypolca")),
        fasta=f"{POLISH_DIR}/assembly_pypolca.fasta",
        report=f"{POLISH_DIR}/pypolca.report",
        vcf=f"{POLISH_DIR}/pypolca.vcf",
    log:
        f"{POLISH_DIR}/pypolca.log",
    conda:
        "../envs/pypolca.yaml"
    threads: 16
    params:
        args=config["pypolca_args"],
    shell:
        """
        pypolca run --careful --force --threads {threads} {params.args} --prefix pypolca \
            --reads1 {input.r1:q} --reads2 {input.r2:q} \
            --assembly {input.fasta:q} --output {output.work_dir:q} &> {log:q}
        cp {output.work_dir:q}/pypolca_corrected.fasta {output.fasta:q}
        cp {output.work_dir:q}/pypolca.report {output.report:q}
        cp {output.work_dir:q}/pypolca.vcf {output.vcf:q}
        """


# Result of the last selected polishing step.
polished_assembly = (
    rules.polish_w_pypolca.output.fasta if USE_SHORT_READS else long_read_result
)
