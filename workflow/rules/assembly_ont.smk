"""
Assembly
#-- Default scheme flye -> racon [4 rounds] -> medaka -> Nextpolish
#-- Other scheme flye -> medaka -> Nextpolish
#-- Quality control scheme -> raven -> medaka -> Nextpolish
====
 - raven is faster
 - flye is more accurate but slow (recommended for final analysis)
"""

def ONT_ASSEMBLY():
    if config["ONT_ASSEMBLY"] == True:
        ONT_ASSEMBLY = [expand( assembly_dir_all + "{sample}.fasta", sample=sample)]
        return ONT_ASSEMBLY
    else:
        return []


if config["assembly_software"] == "flye":
    ruleorder: proceed_with_flye_assembly > proceed_with_raven_assembly
    ruleorder: flye_version > raven_version
elif config["assembly_software"] == "raven":
    ruleorder: proceed_with_raven_assembly > proceed_with_flye_assembly
    ruleorder: raven_version > flye_version

#Flye
if "flye_arguments" in config:
    flye_arguments= config["flye_arguments"]
else:
    flye_arguments= ""
    
    
rule flye_assembly:
    input:
        #read =  lambda wildcards: config["samples"][wildcards.sample]["path"],
        read =  results_per_sample_dir + "{sample}/1_quality_ont_reads/filtered.fastq",
    output:
        flye_dir = directory (results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye"),
        flye_assembly_fasta = results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye/assembly.fasta",
        #assembly_fasta = temp(results_per_sample_dir + "{sample}/2_flye_assembly_ont/assembly.fasta"),
    threads: 32
    conda:
        envs_folder + "flye.yaml"
    message: "Executing flye assembler on {wildcards.sample} - This may take a while"
    log: results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye.log"
    params:
        flye_polishing_iterartions="-i " + config["flye_polishing_iterartions"] if config["flye_polishing_iterartions"] else "",
#        flye_dir = temp(directory (results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye")),
        assembly_dir = directory (results_per_sample_dir + "{sample}/2_flye_assembly_ont")
    shell:
        "flye --nano-hq {input.read} -o {output.flye_dir} -t {threads} {params.flye_polishing_iterartions} {flye_arguments}"
#        " && cp {params.flye_dir}/assembly.fasta {output.flye_assembly_fasta}"
#        " && cp {params.flye_dir}/assembly{{.fasta,_graph.gfa,_info.txt}} {params.assembly_dir}/"
#        " && cp {params.flye_dir}/flye.log {log}"

rule copy_flye_data:
    input:
        flye_dir = results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye",
        flye_final_assembly = results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye/assembly.fasta",
    output:
        flye_final_assembly = results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye_assembly.fasta",
#        temp_assembly_fasta = temp(results_per_sample_dir + "{sample}/3_polished_assembly/assembly.fasta"),
    conda:
        envs_folder + "flye.yaml"
    log: results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye.log"
    params:
#        flye_dir = temp(results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye"),
        assembly_dir = directory (results_per_sample_dir + "{sample}/2_flye_assembly_ont")
    shell:
        "cp {input.flye_dir}/assembly.fasta {output.flye_final_assembly}"
#        " && cp {input.flye_dir}/assembly.fasta {output.temp_assembly_fasta}"
        " && cp {input.flye_dir}/assembly{{_graph.gfa,_info.txt}} {params.assembly_dir}/"
        " && cp {input.flye_dir}/flye.log {log}"

rule proceed_with_flye_assembly:
    input:
        flye_final_assembly = results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye_assembly.fasta",
    output:
        assembly_fasta = temp(results_per_sample_dir + "{sample}/3_polished_assembly/assembler_output.fasta"),
    shell:
        "cp {input} {output}"

rule flye_version:
    output:
        temp(working_dir + "assembly_version.txt"),
    conda:
      envs_folder + "flye.yaml"
    shell:
        """
        echo -ne "flye " > {output} && flye --version >> {output}
        """

rule raven_assembly:
    input:
        #read =  lambda wildcards: config["samples"][wildcards.sample]["path"],
        read =  results_per_sample_dir + "{sample}/1_quality_ont_reads/filtered.fastq",
    output:
        raven_assembly_fasta = results_per_sample_dir + "{sample}/2_raven_assembly_ont/raven_assembly.fasta",
#        assembly_fasta = temp(results_per_sample_dir + "{sample}/3_polished_assembly/assembly.fasta"),
    threads: 32
    conda:
        envs_folder + "raven.yaml"
    message: "Executing raven assembler on {wildcards.sample}"
    log: results_per_sample_dir + "{sample}/2_raven_assembly_ont/raven.log"
    params:
        assembly_dir = directory (results_per_sample_dir + "{sample}/2_raven_assembly_ont")
    shell:
        "raven -t {threads} {input.read} > {output.raven_assembly_fasta} 2> {log}"
#        " && cp {output.raven_assembly_fasta} {output.assembly_fasta}"

rule proceed_with_raven_assembly:
    input:
        raven_assembly_fasta = results_per_sample_dir + "{sample}/2_raven_assembly_ont/raven_assembly.fasta",
    output:
        assembly_fasta = temp(results_per_sample_dir + "{sample}/3_polished_assembly/assembler_output.fasta"),
    shell:
        "cp {input} {output}"

rule raven_version:
    output:
        temp(working_dir + "assembly_version.txt"),
    conda:
      envs_folder + "raven.yaml"
    shell:
        """
        echo -ne "raven " > {output} && raven --version >> {output}
        """

# rule canu_assembly:
#     input:
#         read =  results_per_sample_dir + "{sample}/1_quality_ont_reads/filtered.fastq",
# #        read =  lambda wildcards: config["samples"][wildcards.sample]["path"],
#     output:
#         canu_assembly_fasta = results_per_sample_dir + "{sample}/2_canu_assembly_ont/canu_assembly.fasta",
# #        assembly_fasta = temp(results_per_sample_dir + "{sample}/3_polished_assembly/assembly.fasta"),
#     threads: 32
#     conda:
#         envs_folder + "canu.yaml"
#     message: "Executing canu assembler on {wildcards.sample}"
#     log: results_per_sample_dir + "{sample}/2_raven_assembly_ont/canu.log"
#     params:
#         assembly_dir = directory (results_per_sample_dir + "{sample}/2_raven_assembly_ont")
#         genome_size = ''
#     shell:
#         "raven -t {threads} {input.read} > {output.raven_assembly_fasta} 2> {log}"
