"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""


def ONT_QUALITY():
    if config["ONT_QUALITY"] == True:
        QC = [rules.collect_nanoq.output.tsv]
        if config["porechop_adatpter_trimming"] == True:
            QC.append(
                [
                    expand(rules.run_porechop.output.trimmed_reads, sample=SAMPLES_NP),
                    expand(rules.porechop_version.output.version, sample=SAMPLES_NP),
                ]
            )
        QC.append(
            [
                expand(rules.run_filtlong.output.filtered_reads, sample=SAMPLES_NP),
                expand(rules.filtlong_version.output.version, sample=SAMPLES_NP),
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
        version=results_per_sample_dir + "{sample}/1_quality_ont_reads/nanoq_version.txt",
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


rule run_porechop:  #this tool is no longer supported - trim adaptor with guppy
    input:
        read=lambda wildcards: get_nanopore_fastq(wildcards),
    output:
        trimmed_reads=results_per_sample_dir + "{sample}/1_quality_ont_reads/trimmed.fastq",
    threads: 16
    conda:
        envs_dir + "porechop.yaml"
    message:
        "Executing porechop on {wildcards.sample}"
    log:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/porechop.log",
    params:
        porechop_args=config["porechop_args"],
    shell:
        """
        porechop {params.porechop_args} -t {threads} \
            -i {input.read} \
            -o {output.trimmed_reads} 2>&1 | tee {log} >/dev/null 
        """


rule porechop_version:
    output:
        version=results_per_sample_dir + "{sample}/1_quality_ont_reads/porechop_version.txt",
    conda:
        envs_dir + "porechop.yaml"
    shell:
        """
        echo -ne "porechop " > {output.version} && porechop --version >> {output.version}
        """


rule run_filtlong:  #filter for long reads
    input:
        rules.run_porechop.output.trimmed_reads
        if config["porechop_adatpter_trimming"] == True
        else lambda wildcards: get_nanopore_fastq(wildcards),
    output:
        filtered_reads=results_per_sample_dir + "{sample}/1_quality_ont_reads/filtered.fastq",
    threads: 16
    conda:
        envs_dir + "filtlong.yaml"
    message:
        "Executing Filtlong on {wildcards.sample}"
    log:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/filtlong.log",
    params:
        filtlong_min_length=str(config["filtlong_min_length"]),
        filtlong_keep_percent=str(config["filtlong_keep_percent"]),
        filtlong_arguments=config["filtlong_arguments"],
    shell:
        """
        filtlong {params.filtlong_arguments} \
            --min_length {params.filtlong_min_length} \
            --keep_percent {params.filtlong_keep_percent} \
            {input} > {output.filtered_reads} 2> {log} 
        """


rule compress_filtlong_fastq:
    input:
        rules.run_filtlong.output.filtered_reads,
    output:
        compress=results_per_sample_dir + "{sample}/1_quality_ont_reads/{sample}_filtlong.fastq.gz",
    threads: 4
    conda:
        envs_dir + "pigz.yaml"
    shell:
        """
        pigz --fast -p {threads} {input} > {output.compress}
        """


rule filtlong_version:
    output:
        version=results_per_sample_dir + "{sample}/1_quality_ont_reads/filtlong_version.txt",
    conda:
        envs_dir + "filtlong.yaml"
    shell:
        """
        filtlong --version &> {output}
        """
