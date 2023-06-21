"""
Assembly polishing with long read only
    1. racon 4 rounds of polishing (preceeded by minimap2) -> can be skipped with --skip racon as new medaka models are well trained on the flye output assembly.
    2. medaka (one polish)
    3. Nextpolish with the longreads only
"""

if 'skip_racon' in config:
    if config["skip_racon"] == True or config["skip_racon"] == 'True':
        ruleorder: medaka_input_skip_racon  > medaka_input_from_racon
    elif config["skip_racon"] == False or config["skip_racon"] == 'False':
        ruleorder: medaka_input_from_racon > medaka_input_skip_racon
else: #donot skip
    ruleorder: medaka_input_from_racon > medaka_input_skip_racon


rule racon_polish:
    input:
        read =  lambda wildcards: config["samples"][wildcards.sample]["nanopore_path"],
        assembly_fasta = results_per_sample_dir + "{sample}/3_polished_assembly/assembler_output.fasta",
    output:
        racon_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/racon")),
        racon_initial_file = temp(results_per_sample_dir + "{sample}/3_polished_assembly/racon/assembly_itr_0.fasta"),
#        racon_assembly_polish = results_per_sample_dir + "{sample}/2a_polished_assembly_ont_only/assembly_racon.fasta",
#        medaka_initial_file = temp(results_per_sample_dir + "{sample}/2a_polished_assembly_ont_only/medaka/input.fasta"),
    threads: 32
    conda:
        envs_folder + "racon.yaml"
    log: results_per_sample_dir + "{sample}/3_polished_assembly/racon.log"
    params:
        racon_maximum_iteration="4",
#        racon_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/racon")),
    shell:
        """
        ISNUMBER="^[0-9]+$"
        if ! [[ {params.racon_maximum_iteration} =~ $ISNUMBER ]] ; then
            RACON_ITERATIONS="1"
        elif [[ {params.racon_maximum_iteration} == "1" ]] ; then
            RACON_ITERATIONS="1"
        else
            ITERATIONS={params.racon_maximum_iteration}
            RACON_ITERATIONS="$((ITERATIONS-1))"
        fi
            cp {input.assembly_fasta} {output.racon_initial_file}
        for i in `seq 0 $RACON_ITERATIONS`; do
            minimap2 -t {threads} -ax map-ont {output.racon_dir}/assembly_itr_"${{i}}".fasta {input.read} -o {output.racon_dir}/mapping_assembly_itr_"${{i}}".aln.sam 2>&1 | tee -a {log}
            racon -t {threads} {input.read} {output.racon_dir}/mapping_assembly_itr_"${{i}}".aln.sam {output.racon_dir}/assembly_itr_"${{i}}".fasta 1> {output.racon_dir}/assembly_itr_"$((i+=1))".fasta 2>> {log};
        done
        """
#            cp {params.racon_dir}/assembly_itr_"$((RACON_ITERATIONS+=1))".fasta {output.racon_assembly_polish}
#            cp {params.racon_dir}/assembly_itr_"$((RACON_ITERATIONS+=1))".fasta {output.medaka_initial_file}

rule copy_racon_data:
    input:
        racon_dir = results_per_sample_dir + "{sample}/3_polished_assembly/racon",
        racon_initial_file = results_per_sample_dir + "{sample}/3_polished_assembly/racon/assembly_itr_0.fasta",
    output:
        racon_assembly_polish = results_per_sample_dir + "{sample}/3_polished_assembly/assembly_racon.fasta",
#        medaka_initial_file = temp(results_per_sample_dir + "{sample}/3_polished_assembly/medaka_input.fasta"),
    params:
        racon_maximum_iteration="4",
        racon_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/racon")),
    shell:
        """
        ISNUMBER="^[0-9]+$"
        if ! [[ {params.racon_maximum_iteration} =~ $ISNUMBER ]] ; then
            ITERATIONS="1"
        else
            ITERATIONS={params.racon_maximum_iteration}
        fi
        cp {input.racon_dir}/assembly_itr_"$ITERATIONS".fasta {output.racon_assembly_polish}
        """
#        cp {input.racon_dir}/assembly_itr_"$ITERATIONS".fasta {output.medaka_initial_file}

rule medaka_input_from_racon:
    input:
        results_per_sample_dir + "{sample}/3_polished_assembly/assembly_racon.fasta",
    output:
        temp(results_per_sample_dir + "{sample}/3_polished_assembly/medaka_input.fasta"),
    shell:
        "cp {input} {output}"

rule medaka_input_skip_racon:#copy input file for medaka from assembly not racon
    input:
        results_per_sample_dir + "{sample}/3_polished_assembly/assembler_output.fasta",
    output:
        temp(results_per_sample_dir + "{sample}/3_polished_assembly/medaka_input.fasta"),
    message: "No racon polish"
    shell:
        "cp {input} {output}"

rule medaka_polish:
    input:
        read =  lambda wildcards: config["samples"][wildcards.sample]["nanopore_path"],
        medaka_initial_file = results_per_sample_dir + "{sample}/3_polished_assembly/medaka_input.fasta"
        #if skip_racon_polishing = true else  results_per_sample_dir + "{sample}/assembly/assembly.fasta"]
    output:
        medaka_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/medaka")),
        medaka_unneeded_fai = temp(results_per_sample_dir + "{sample}/3_polished_assembly/medaka_input.fasta.fai"),
        medaka_unneeded_mmi = temp(results_per_sample_dir + "{sample}/3_polished_assembly/medaka_input.fasta.map-ont.mmi"),
        medaka_assembly_polish = results_per_sample_dir + "{sample}/3_polished_assembly/assembly_medaka.fasta",
    threads: workflow.cores * 0.5
    conda:
        envs_folder + "medaka.yaml"
    log: results_per_sample_dir + "{sample}/3_polished_assembly/medaka.log"
    params:
#        medaka_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/medaka")),
        medaka_model=config["medaka_model"]
    shell:
        """
        export CUDA_VISIBLE_DEVICES="" #https://github.com/nanoporetech/medaka/issues/411
        medaka_consensus -i {input.read} -d {input.medaka_initial_file} -t {threads} -m {params.medaka_model} -o {output.medaka_dir} -f -x 2>&1 | tee {log}
        cp {output.medaka_dir}/consensus.fasta {output.medaka_assembly_polish}
        """

rule medaka_version:
    output:
        temp(working_dir + "medaka_version.txt"),
    conda:
      envs_folder + "medaka.yaml"
    shell:
        "medaka --version &> {output}"


rule final_assembly_after_medaka:
    input:
        medaka_assembly_polish = results_per_sample_dir + "{sample}/3_polished_assembly/assembly_medaka.fasta",
    output:
        final_polished = assembly_dir_all + "{sample}.fasta",
    shell:
        "cp {input} {output}"
# add next polish here 
