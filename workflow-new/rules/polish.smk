"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""

# ======================================================
# long read polishing
# ======================================================


rule run_racon_polish:
    input:
        read=lambda wildcards: get_nanopore_fastq(wildcards),
        assembly_fasta=rules.copy_flye_data.output.flye_final_assembly,
    output:
        racon_dir=temp(directory(results_per_sample_dir + "{sample}/3_polished_assembly/racon")),
        racon_initial_file=temp(
            results_per_sample_dir + "{sample}/3_polished_assembly/racon/assembly_itr_0.fasta"
        ),
        fasta=results_per_sample_dir + "{sample}/3_polished_assembly/assembly_racon.fasta",
    threads: 32
    conda:
        envs_dir + "racon.yaml"
    log:
        results_per_sample_dir + "{sample}/3_polished_assembly/racon.log",
    params:
        racon_maximum_iteration=str(config["racon_polishing_iteration"]),
    shell:
        """
        if [[ {params.racon_maximum_iteration} == "1" ]] ; then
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

        cp {output.racon_dir}/assembly_itr_"$((RACON_ITERATIONS+=1))".fasta {output.fasta}
        """


rule run_medaka_polish:
    input:
        read=lambda wildcards: get_nanopore_fastq(wildcards),
        medaka_initial_file=rules.run_racon_polish.output.fasta
        if config["racon_polishing"] == True
        else rules.copy_flye_data.output.flye_final_assembly,
    output:
        medaka_dir=temp(directory(results_per_sample_dir + "{sample}/3_polished_assembly/medaka")),
        medaka_assembly_polish=results_per_sample_dir
        + "{sample}/3_polished_assembly/assembly_medaka.fasta",
    threads: workflow.cores * 0.5 if workflow.cores > 8 else 8
    conda:
        envs_dir + "medaka.yaml"
    log:
        results_per_sample_dir + "{sample}/3_polished_assembly/medaka.log",
    params:
        medaka_model=config["medaka_model"],
    shell:
        """
        export CUDA_VISIBLE_DEVICES="" #https://github.com/nanoporetech/medaka/issues/411
        medaka_consensus  -f -x \
            -i {input.read} \
            -d {input.medaka_initial_file} \
            -t {threads} \
            -m {params.medaka_model} \
            -o {output.medaka_dir}  2>&1 | tee {log} >/dev/null

        cp {output.medaka_dir}/consensus.fasta {output.medaka_assembly_polish}
        """


rule medaka_version:
    output:
        version=results_per_sample_dir + "{sample}/medaka_version.txt",
    conda:
        envs_dir + "medaka.yaml"
    shell:
        "medaka --version &> {output}"


# ======================================================
# short read polishing
# ======================================================


rule run_polypolish:
    input:
        assembly=rules.run_medaka_polish.output.medaka_assembly_polish
        if config["long_read_polishing"]
        else rules.copy_flye_data.output.flye_final_assembly,
        short_r1=lambda wildcards: get_illumina_r1(wildcards),
        short_r2=lambda wildcards: get_illumina_r2(wildcards),
    output:
        polypolish_dir=temp(
            directory(results_per_sample_dir + "{sample}/3_polished_assembly/polypolish")
        ),
        polypolish_initial_file=temp(
            results_per_sample_dir + "{sample}/3_polished_assembly/polypolish/assembly_itr_0.fasta"
        ),
    threads: 32
    conda:
        envs_dir + "polypolish.yaml"
    log:
        results_per_sample_dir + "{sample}/3_polished_assembly/polypolish.log",
    params:
        polypolish_maximum_iteration=str(config["polypolish_iteration"]),
    shell:  #use --debug to a file and grep "changed" if wc-l > 1 then proceed with next iteration else end polishing
        """
        if [[ {params.polypolish_maximum_iteration} == "1" ]] ; then
            POLYPOLISH_ITERATIONS="1"
        else
            ITERATIONS={params.polypolish_maximum_iteration};
            POLYPOLISH_ITERATIONS="$((ITERATIONS-1))"
        fi
        mkdir -p {output.polypolish_dir} && 
        cp {input.assembly} {output.polypolish_initial_file} && 
        for i in `seq 0 $POLYPOLISH_ITERATIONS`; do
            bwa index {output.polypolish_dir}/assembly_itr_"${{i}}".fasta  2>&1 | tee -a {log} ;
            bwa mem -t {threads} -a {output.polypolish_dir}/assembly_itr_"${{i}}".fasta {input.short_r1} 1> {output.polypolish_dir}/polished_r1.sam  2>> {log} ;
            bwa mem -t {threads} -a {output.polypolish_dir}/assembly_itr_"${{i}}".fasta {input.short_r2} 1> {output.polypolish_dir}/polished_r2.sam  2>> {log} ;
            polypolish {output.polypolish_dir}/assembly_itr_"${{i}}".fasta {output.polypolish_dir}/polished_r1.sam {output.polypolish_dir}/polished_r2.sam 1> {output.polypolish_dir}/assembly_itr_"$((i+=1))".fasta 2>> {log};
        done
        """


rule polypolish_version:
    output:
        results_per_sample_dir + "{sample}/3_polished_assembly/polypolish_version.txt",
    conda:
        envs_dir + "polypolish.yaml"
    shell:  #use --debug to a file and grep "changed" if wc-l > 1 then proceed with next iteration else end polishing
        """
        echo -ne "bwa " > {output} 
        bwa 2>&1 | grep  Version: >> {output} || true  # ignore the exit code of bwa 
        polypolish --version >> {output}
        """


rule polypolish_assembly_rename:
    input:
        polypolish_dir=results_per_sample_dir + "{sample}/3_polished_assembly/polypolish",
        polypolish_initial_file=results_per_sample_dir
        + "{sample}/3_polished_assembly/polypolish/assembly_itr_0.fasta",
    output:
        assembly=results_per_sample_dir + "{sample}/3_polished_assembly/assembly_polypolish.fasta",
    conda:
        envs_dir + "seqkit.yaml"
    params:
        itrs=str(config["polypolish_iteration"]),
    shell:
        """
        seqkit replace -p "_polypolish" -r "" \
        {input.polypolish_dir}/assembly_itr_{params.itrs}.fasta -o {output.assembly}
        """
