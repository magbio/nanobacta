# Reorientation of circular contigs with Dnaapler.


# Contigs that are not a closed circle are not rotated. The rotation would move the gap between their end and
# their start into the contig.
rule noncircular_contigs:
    input:
        circles=rules.select_flye_run.output.circles,
    output:
        table=f"{ROTATION_DIR}/noncircular_contigs.tsv",
    log:
        f"{ROTATION_DIR}/noncircular_contigs.log",
    shell:
        """awk 'NR == 1 || $NF == "N"' {input.circles:q} > {output.table:q} 2> {log:q}"""


rule rotate_genome:
    input:
        fasta=rules.select_flye_run.output.fasta,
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
    else rules.select_flye_run.output.fasta
)
