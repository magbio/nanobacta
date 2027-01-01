# Plasmid assembly with Plassembler (optional).


# Runs only if no database is given.
rule plassembler_download:
    output:
        db=temp(directory(f"{RESULTS}/plassembler-db")),
    log:
        f"{ALL_DIR}/logs/plassembler_download.log",
    conda:
        "../envs/plassembler.yaml"
    shell:
        "plassembler download --force --database {output.db:q} &> {log:q}"


# Filtlong prefers long reads and can remove the reads of small plasmids. Plassembler therefore uses
# a random subset of the raw long reads.
rule plassembler:
    input:
        fasta=rules.select_flye_run.output.fasta,
        info=rules.select_flye_run.output.info,
        long_reads=rules.run_rasusa.output.reads,
        short_reads=(
            [rules.trim_short_reads.output.r1, rules.trim_short_reads.output.r2]
            if HYBRID
            else []
        ),
        db=config["plassembler_db"] or rules.plassembler_download.output.db,
    output:
        work_dir=directory(f"{PLASMID_DIR}/plassembler_out"),
        flye_dir=temp(directory(f"{PLASMID_DIR}/flye")),
    log:
        f"{PLASMID_DIR}/plassembler.log",
    conda:
        "../envs/plassembler.yaml"
    threads: 16
    params:
        command="run" if HYBRID else "long",
        short_reads=lambda wildcards, input: (
            ["--short_one", input.short_reads[0], "--short_two", input.short_reads[1]]
            if HYBRID
            else []
        ),
        args=config["plassembler_args"],
    shell:
        """
        mkdir -p {output.flye_dir:q}
        cp {input.fasta:q} {output.flye_dir:q}/assembly.fasta
        cp {input.info:q} {output.flye_dir:q}/assembly_info.txt
        plassembler {params.command} --force --skip_qc {params.args} --threads {threads} \
            --database {input.db:q} --flye_directory {output.flye_dir:q} \
            --longreads {input.long_reads:q} {params.short_reads:q} \
            --outdir {output.work_dir:q} &> {log:q}
        """


rule collect_plassembler:
    input:
        work_dir=rules.plassembler.output.work_dir,
    output:
        fasta=f"{ALL_DIR}/plasmids/{{sample}}_plasmids.fasta",
    log:
        f"{PLASMID_DIR}/collect_plassembler.log",
    shell:
        "cp {input.work_dir:q}/plassembler_plasmids.fasta {output.fasta:q} 2> {log:q}"


rule add_sample_name_to_plassembler:
    input:
        work_dir=rules.plassembler.output.work_dir,
    output:
        table=f"{PLASMID_DIR}/plassembler_summary.tsv",
    log:
        f"{PLASMID_DIR}/add_sample_name_to_plassembler.log",
    shell:
        r"""
        awk -v OFS='\t' '{{print (NR == 1 ? "sample_name" : "{wildcards.sample}"), $0}}' \
            {input.work_dir:q}/plassembler_summary.tsv > {output.table:q} 2> {log:q}
        """


rule summary_plassembler:
    input:
        expand(rules.add_sample_name_to_plassembler.output.table, sample=SAMPLES),
    output:
        table=f"{ALL_DIR}/plasmid_summary.tsv",
    log:
        f"{ALL_DIR}/logs/summary_plassembler.log",
    conda:
        "../envs/tables.yaml"
    shell:
        "csvtk concat -t {input:q} -o {output.table:q} 2> {log:q}"


if config["assemble_plasmids"]:
    TARGETS += expand(rules.collect_plassembler.output.fasta, sample=SAMPLES)
    TARGETS += rules.summary_plassembler.output
