"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""


def READ_QUALITY():
    if config["READ_QUALITY"] == True:
        QC = [rules.collect_nanoq.output.tsv]
        QC.append(rules.nanoq_version.output.version)
        if config["use_porechop"] == True:
            QC.append(
                [
                    # expand(rules.run_porechop.output.trimmed_reads, sample=SAMPLES_NP),
                    rules.porechop_version.output.version
                ]
            )
        if config["use_filtlong"] == True:
            QC.append(
                [
                    expand(rules.run_filtlong.output.filtered_reads, sample=SAMPLES_NP),
                    rules.filtlong_version.output.version
                ]
        )
        if config["use_rasusa"] == True:
            QC.append(
                [
                    expand(rules.run_rasusa.output.reads, sample=SAMPLES_NP),
                    rules.rasusa_version.output.version
                ]
        )
        return QC
    else:
        return []


"""
nanoq
"""


rule run_nanoq:
    input:
        read=lambda wildcards: get_nanopore_fastq(wildcards),
    output:
        stats=temp(results_per_sample_dir + "{sample}/1_quality_ont_reads/fastq_stats.txt"),
        stats_tsv=results_per_sample_dir + "{sample}/1_quality_ont_reads/fastq_stats.tsv",
    threads: 16
    conda:
        envs_dir + "nanoq.yaml"
    shell:
        """
        nanoq  --header --stats --input {input} --report {output.stats}
        csvtk space2tab {output.stats} | 
            csvtk mutate2 -t -e " '{wildcards.sample}' " -n sample  | 
            csvtk cut -t -f sample,reads,bases,n50,longest,shortest,mean_length,median_length,mean_quality,median_quality \
                -o {output.stats_tsv}
        """


rule nanoq_version:
    output:
        version=results_all_samples_dir + "versions/nanoq_version.txt",
    conda:
        envs_dir + "nanoq.yaml"
    shell:
        """
        nanoq --version > {output.version}
        """


rule collect_nanoq:
    input:
        expand(rules.run_nanoq.output.stats_tsv, sample=SAMPLES_NP),
    output:
        tsv=results_all_samples_dir + "ont_reads_stats.tsv",
        excel=results_all_samples_dir + "ont_reads_stats.xlsx",
    conda:
        envs_dir + "csvtk.yaml"
    params:
        " -d ' ' -T ",
    shell:
        """
        csvtk concat -t {input} {params} > {output.tsv}
        csvtk csv2xlsx --format-numbers --tabs -E -I  {output.tsv} -o {output.excel}
        """


"""
quality filtering
"""


rule run_porechop:
    input:
        read=lambda wildcards: get_nanopore_fastq(wildcards),
    output:
        trimmed_reads=temp(results_per_sample_dir + "{sample}/1_quality_ont_reads/trimmed.fastq"),
        temp_trim_reads=temp(results_per_sample_dir + "{sample}/1_quality_ont_reads/temp_trimmed.fastq"),
    threads: 16
    conda:
        envs_dir + "porechop.yaml"
    message:
        "Executing porechop on {wildcards.sample}"
    log:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/porechop.log",
    params:
        porechop_args=config["porechop_args"] if config["porechop_args"] is not None else '',
    shell:
        # add seqkit rename to avoid error due to duplicated ids after trimming (so far no release of this fix): https://github.com/bonsai-team/Porechop_ABI/issues/25, https://github.com/bonsai-team/Porechop_ABI/pull/17
        """
        porechop_abi {params.porechop_args} -t {threads} \
            -i {input.read} \
            -o {output.temp_trim_reads} 2>&1 | tee {log} >/dev/null 
        seqkit rename --quiet --id-regexp "^([^[:space:]]+)" -o {output.trimmed_reads} {output.temp_trim_reads}
        """


rule porechop_version:
    output:
        version=results_all_samples_dir + "versions/porechop_version.txt",
    conda:
        envs_dir + "porechop.yaml"
    shell:
        """
        echo -ne "porechop " > {output.version} && porechop_abi --version >> {output.version}
        """


rule run_rasusa:  #filter for long reads
    input:
        rules.run_porechop.output.trimmed_reads
        if config["use_porechop"] == True
        else lambda wildcards: get_nanopore_fastq(wildcards),
    output:
        reads=results_per_sample_dir + "{sample}/1_quality_ont_reads/subsampled.fastq.gz",
    threads: 16
    conda:
        envs_dir + "rasusa.yaml"
    message:
        "Executing rasusa on {wildcards.sample}"
    log:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/rasusa.log",
    params:
        rasusa_args=config["rasusa_args"] if config["rasusa_args"] is not None else '',
    shell:
        """
        rasusa reads {params.rasusa_args} \
            -o {output.reads} {input} 2> {log} 
        """


rule rasusa_version:
    output:
        version=results_all_samples_dir + "versions/rasusa_version.txt",
    conda:
        envs_dir + "rasusa.yaml"
    shell:
        """
        rasusa --version &> {output}
        """

def filtlong_input():
    if config["use_rasusa"] == True:
        return rules.run_rasusa.output.reads
    elif config["use_porechop"] == True:
        return rules.run_porechop.output.trimmed_reads
    else:
        return lambda wildcards: get_nanopore_fastq(wildcards)
        


rule run_filtlong:  #filter for long reads
    input: filtlong_input(),
    output:
        filtered_reads=results_per_sample_dir + "{sample}/1_quality_ont_reads/filtered.fastq.gz",
    threads: 16
    conda:
        envs_dir + "filtlong.yaml"
    message:
        "Executing Filtlong on {wildcards.sample}"
    log:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/filtlong.log",
    params:
        filtlong_args=config["filtlong_args"] if config["filtlong_args"] is not None else '',
    shell:
        """
        filtlong {params.filtlong_args} \
            {input} 2> {log} | pigz > {output.filtered_reads}  
        """


rule filtlong_version:
    output:
        version=results_all_samples_dir + "versions/filtlong_version.txt",
    conda:
        envs_dir + "filtlong.yaml"
    shell:
        """
        filtlong --version &> {output}
        """


rule trim_short_reads:
    input:
        sample = lambda wildcards: [get_illumina_r1(wildcards), get_illumina_r2(wildcards)]
    output:
        trimmed=[
            temp(results_per_sample_dir + "{sample}/1_quality_ont_reads/{sample}.1.fastq"), 
            temp(results_per_sample_dir + "{sample}/1_quality_ont_reads/{sample}.2.fastq"),
            ],
        html= results_per_sample_dir + "{sample}/1_quality_ont_reads/fastp.html",
        json= results_per_sample_dir + "{sample}/1_quality_ont_reads/fastp.json"
    log:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/fastp.log"
    params:
        adapters="--adapter_sequence ACGGCTAGCTA --adapter_sequence_r2 AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
        extra="--detect_adapter_for_pe  --correction --trim_poly_x --qualified_quality_phred 20"
    threads: 4
    wrapper:
        "0.71.0/bio/fastp"