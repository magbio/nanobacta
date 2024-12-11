"""
Copyright (c) 2024, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""

if config["plassembler_strategy"] == "long": 
    ruleorder: plassembler_long > plassembler
elif config["plassembler_strategy"] == "hybrid": 
    ruleorder: plassembler > plassembler_long

def PLASMIDS():
    if config["assemble_plasmids"] == True:
        PLASMIDS= []
        PLASMIDS.append([expand(rules.plassembler_version.output.version, sample = SAMPLES_NP)])
        PLASMIDS.append([expand(rules.collect_plassembler.output, sample = SAMPLES_NP)])
        PLASMIDS.append(rules.summary_plassembler.output)
        return PLASMIDS
    else:
        return []


rule plassembler_download:
    output:
        db=temp(directory(working_dir + "plassembler-db")),
    threads: workflow.cores * 0.25 if workflow.cores > 4 else 4
    conda:
        envs_dir + "plassembler.yaml"
    shell:
        """
        plassembler download --force \
        --database  {output.db} &> /dev/null
        """


rule plassembler:
    input:
        flye=rules.run_flye_assembly.output.flye_dir,
        long= assembly_input(), # lambda wildcards: get_nanopore_fastq(wildcards) -> plassembler uses short reads first,
        short_r1=lambda wildcards: get_illumina_r1(wildcards),
        short_r2=lambda wildcards: get_illumina_r2(wildcards),
        db=config["plassembler_db"] if config["plassembler_db"] is not None else rules.plassembler_download.output.db,
    output:
        plasmids_dir=directory(results_per_sample_dir + "{sample}/plasmids/plassembler_out"),
        summary=results_per_sample_dir
        + "{sample}/plasmids/plassembler_out/plassembler_summary.tsv",
        fasta=results_per_sample_dir
        + "{sample}/plasmids/plassembler_out/plassembler_plasmids.fasta",
    threads: workflow.cores * 0.25 if workflow.cores > 4 else 4
    conda:
        envs_dir + "plassembler.yaml"
    log:
        results_per_sample_dir + "{sample}/plasmids/plassembler.log",
    params:
        plassembler_args=config["plassembler_args"] if config["plassembler_args"] is not None else "",
    shell:
        """
        plassembler run --force --skip_qc {params.plassembler_args}\
        --database  {input.db} \
        --longreads {input.long} \
        --short_one {input.short_r1} \
        --short_two {input.short_r2} \
        --outdir {output.plasmids_dir} \
        --threads {threads} \
        --flye_directory {input.flye} &> {log}
        """


rule plassembler_long:
    input:
        flye=rules.run_flye_assembly.output.flye_dir,
        long= lambda wildcards: get_nanopore_fastq(wildcards), # better NOT to use the filtered reads, because some tools selectively filters out plasmid reads
        db=config["plassembler_db"] if config["plassembler_db"] is not None else rules.plassembler_download.output.db,
    output:
        plasmids_dir=directory(results_per_sample_dir + "{sample}/plasmids/plassembler_out"),
        summary=results_per_sample_dir
        + "{sample}/plasmids/plassembler_out/plassembler_summary.tsv",
        fasta=results_per_sample_dir
        + "{sample}/plasmids/plassembler_out/plassembler_plasmids.fasta",
    threads: workflow.cores * 0.25 if workflow.cores > 4 else 4
    conda:
        envs_dir + "plassembler.yaml"
    log:
        results_per_sample_dir + "{sample}/plasmids/plassembler.log",
    params:
        plassembler_args=config["plassembler_args"] if config["plassembler_args"] is not None else "",
    shell:
        """
        plassembler long --force --skip_qc {params.plassembler_args}\
        --database  {input.db} \
        --longreads {input.long} \
        --outdir {output.plasmids_dir} \
        --threads {threads} \
        --flye_directory {input.flye} &> {log}
        """


rule add_sample_name_to_plassembler: 
    input: lambda wildcards: rules.plassembler_long.output.summary if config["plassembler_strategy"] == "long" else rules.plassembler.output.summary,
    output: 
        summary=results_per_sample_dir
        + "{sample}/plasmids/plassembler_summary.tsv",
    threads: 1
    shell:
        """
        csvtk mutate2 -n sample_name -e " '{wildcards.sample}' " --at 1 -t {input} -o {output}
        """

rule plassembler_version:
    output:
        version = results_all_samples_dir + "versions/plassembler_version.txt",
    conda:
        envs_dir + "plassembler.yaml"
    shell:  
        """
        plassembler -V > {output.version} 
        """

rule collect_plassembler:
    input: 
        lambda wildcards: rules.plassembler_long.output.fasta if config["plassembler_strategy"] == "long"  else rules.plassembler.output.fasta, #rules.plassembler.output.fasta 
    output:
        results_all_samples_dir + "plasmids/{sample}_plasmids.fasta",
    shell:  
        """
        cp {input} {output}
        """


rule summary_plassembler:
    input: 
        expand(rules.add_sample_name_to_plassembler.output, sample =SAMPLES_NP) 
    output:
        results_all_samples_dir + "plassembler_summary.tsv",
    shell:  
        """
        csvtk concat -t {input}  -o {output}
        """
