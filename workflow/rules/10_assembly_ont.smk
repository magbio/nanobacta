# Long-read assembly with Flye.


rule run_flye_assembly:
    input:
        reads=long_reads,
    output:
        flye_dir=directory(f"{FLYE_DIR}/flye"),
    log:
        f"{FLYE_DIR}/{{sample}}_flye.log",
    priority: 10
    conda:
        "../envs/flye.yaml"
    threads: 32
    params:
        args=config["flye_args"],
    shell:
        "flye {params.args} -t {threads} --nano-hq {input.reads:q} -o {output.flye_dir:q} &> {log:q}"


rule copy_flye_data:
    input:
        flye_dir=rules.run_flye_assembly.output.flye_dir,
    output:
        fasta=f"{FLYE_DIR}/flye_assembly.fasta",
        info=f"{FLYE_DIR}/assembly_info.txt",
        graph=f"{FLYE_DIR}/assembly_graph.gfa",
        flye_log=f"{FLYE_DIR}/flye.log",
    log:
        f"{FLYE_DIR}/copy_flye_data.log",
    shell:
        """
        {{
            cp {input.flye_dir:q}/assembly.fasta {output.fasta:q}
            cp {input.flye_dir:q}/assembly_info.txt {output.info:q}
            cp {input.flye_dir:q}/assembly_graph.gfa {output.graph:q}
            cp {input.flye_dir:q}/flye.log {output.flye_log:q}
        }} 2> {log:q}
        """
