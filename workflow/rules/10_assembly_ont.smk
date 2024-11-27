"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""


def ONT_ASSEMBLY():
    if config["ONT_ASSEMBLY"] == True:
        ONT_ASSEMBLY = [
            expand(assembly_dir_all + "{sample}.fasta", sample=SAMPLES_NP),
            rules.flye_version.output.version
        ]
        if config["LONG_READ_POLISH"] == True:
            ONT_ASSEMBLY.append(
                rules.medaka_version.output.version
                )
        if config["SHORT_READ_POLISH"] == True:
            ONT_ASSEMBLY.append(
                [
                    expand(rules.polypolish_version.output.version, sample=SAMPLES_NP), 
                    rules.pypolca_version.output.version
                    ]
                    )
        return ONT_ASSEMBLY
    else:
        return []


def assembly_input():
    if config["use_filtlong"] == True:
        return rules.run_filtlong.output.filtered_reads
    elif config["use_rasusa"] == True:
        return rules.run_rasusa.output.reads
    elif config["use_porechop"] == True:
        return rules.run_porechop.output.trimmed_reads
    else:
        return lambda wildcards: get_nanopore_fastq(wildcards)


rule run_flye_assembly:
    input:
        read = assembly_input(),
    output:
        flye_dir=directory(results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye"),
        flye_assembly_fasta=results_per_sample_dir
        + "{sample}/2_flye_assembly_ont/flye/assembly.fasta",
    threads: 32
    conda:
        envs_dir + "flye.yaml"
    message:
        "Executing flye assembler on {wildcards.sample} - This may take a while"
    log:
        results_per_sample_dir + "{sample}/2_flye_assembly_ont/{sample}_flye.log",
    priority: 10
    params:
        flye_args=config["flye_args"] if config["flye_args"] is not None else "",
    shell:
        """
        flye {params.flye_args} -t {threads} \
            --nano-hq {input.read} \
            -o {output.flye_dir} 2>&1 | tee {log} >/dev/null
        """


rule copy_flye_data:
    input:
        flye_dir=rules.run_flye_assembly.output.flye_dir,
        flye_final_assembly=rules.run_flye_assembly.output.flye_assembly_fasta,
    output:
        flye_final_assembly=results_per_sample_dir
        + "{sample}/2_flye_assembly_ont/flye_assembly.fasta",
        flye_info=results_per_sample_dir + "{sample}/2_flye_assembly_ont/assembly_info.txt",
        flye_graph=results_per_sample_dir + "{sample}/2_flye_assembly_ont/assembly_graph.gfa",
    conda:
        envs_dir + "flye.yaml"
    log:
        results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye.log",
    params:
        assembly_dir=directory(results_per_sample_dir + "{sample}/2_flye_assembly_ont"),
    shell:
        """
        cp {input.flye_dir}/assembly.fasta {output.flye_final_assembly}
        cp {input.flye_dir}/assembly_info.txt {output.flye_info}
        cp {input.flye_dir}/assembly_graph.gfa {output.flye_graph}
        cp {input.flye_dir}/flye.log {log}
        """


rule flye_version:
    output:
        version=results_all_samples_dir + "versions/flye_version.txt",
    conda:
        envs_dir + "flye.yaml"
    shell:
        """
        echo -ne "flye " > {output.version} && flye --version >> {output.version}
        """
