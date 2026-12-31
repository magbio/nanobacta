# Reorientation of circular contigs with Dnaapler.


# Contigs that Flye did not circularize are not rotated.
rule noncircular_contigs:
    input:
        info=rules.copy_flye_data.output.info,
    output:
        table=f"{ROTATION_DIR}/noncircular_contigs.tsv",
    log:
        f"{ROTATION_DIR}/noncircular_contigs.log",
    shell:
        r"""awk -F '\t' 'NR == 1 || $4 == "N"' {input.info:q} > {output.table:q} 2> {log:q}"""


rule rotate_genome:
    input:
        fasta=rules.copy_flye_data.output.fasta,
        noncircular=rules.noncircular_contigs.output.table,
    output:
        work_dir=temp(directory(f"{SAMPLE_DIR}/tmp_rotation")),
        fasta=f"{ROTATION_DIR}/{{sample}}.fasta",
        summary=f"{ROTATION_DIR}/{{sample}}.reorientation_summary.tsv",
    log:
        f"{ROTATION_DIR}/dnaapler.log",
    conda:
        "../envs/dnaapler.yaml"
    threads: 16
    shell:
        """
        dnaapler all --force --db dnaa,repa --threads {threads} \
            --input {input.fasta:q} --ignore {input.noncircular:q} \
            --prefix {wildcards.sample:q} --output {output.work_dir:q} &> {log:q}
        cp {output.work_dir:q}/{wildcards.sample:q}_reoriented.fasta {output.fasta:q}
        cp {output.work_dir:q}/{wildcards.sample:q}_all_reorientation_summary.tsv {output.summary:q}
        """


draft_assembly = (
    rules.rotate_genome.output.fasta
    if config["ROTATION"]
    else rules.copy_flye_data.output.fasta
)
