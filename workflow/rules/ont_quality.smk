
def ONT_QUALITY():
    if config["ONT_QUALITY"] == True:
        QC = [expand(rules.nanoq.output[2], sample=sample)]
        QC += [rules.collect_nanoq.output[0]]
        # QC += [expand(rules.porechop.output[0], sample=sample)] # these files are temporary 
        QC += [expand(rules.porechop_version.output[0], sample=sample)]
        # QC += [expand(rules.filtlong.output[0], sample=sample)]
        QC += [expand(rules.filtlong_version.output[0], sample=sample)]
        # QC += [expand(rules.compress_filtlong_fastq.output[0], sample=sample)]
        return QC
    else:
        return []


if "porechop_args" in config:
    porechop_args= config["porechop_args"]
else:
    porechop_args= ""
if "filtlong_arguments" in config:
    filtlong_arguments= config["filtlong_arguments"]
else:
    filtlong_arguments= ""
    
"""
nanoq
"""
rule nanoq:
    input:
        read =  lambda wildcards: config["samples"][wildcards.sample]["nanopore_path"],
    output:
        stats = temp(results_per_sample_dir + "{sample}/1_quality_ont_reads/fastq_stats.txt"),
        version = results_per_sample_dir + "{sample}/1_quality_ont_reads/nanoq_version.txt",
        stats_tsv = results_per_sample_dir + "{sample}/1_quality_ont_reads/fastq_stats.tsv",
    threads: 16
    conda:
      envs_folder + "nanoq.yaml"
    shell:
        """
        nanoq  --header --stats --input {input} --report {output.stats}
        csvtk space2tab {output.stats} | 
            csvtk mutate2 -t -e " '{wildcards.sample}' " -n sample  | 
            csvtk cut -t -f sample,reads,bases,n50,longest,shortest,mean_length,median_length,mean_quality,median_quality -o {output.stats_tsv}
        nanoq --version > {output.version}
        """

rule collect_nanoq:
    input:
        expand(rules.nanoq.output[2], sample=sample)
    output:
        tsv = results_all_samples_dir + "ont_reads_stats.tsv",
        excel = results_all_samples_dir + "ont_reads_stats.xlsx",
    conda:
      envs_folder + "csvtk.yaml"
    params: " -d ' ' -T "
    shell:
        """
        csvtk concat -t {input} {params} > {output.tsv}
        csvtk csv2xlsx --tabs -E -I  {output.tsv} -o {output.excel}
        """
"""
quality filtering
"""
rule porechop: #this tool is no longer supported - trim adaptor with guppy
    input:
        read =  lambda wildcards: config["samples"][wildcards.sample]["nanopore_path"],
    output:
        trimmed_reads = results_per_sample_dir + "{sample}/1_quality_ont_reads/timmed.fastq",
    threads: 16
    conda:
      envs_folder + "porechop.yaml",
    message: "Executing porechop on {wildcards.sample}"
    shell:
        "porechop -i {input.read} -t {threads} -o {output.trimmed_reads} {porechop_args} "

rule porechop_version:
    output:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/porechop_version.txt",
    conda:
      envs_folder + "porechop.yaml"
    shell:
        """
        echo -ne "porechop " > {output} && porechop --version >> {output}
        """

rule filtlong: #filter for long reads
    input:
        #read =  lambda wildcards: config["samples"][wildcards.sample]["path"],
        read = results_per_sample_dir + "{sample}/1_quality_ont_reads/timmed.fastq" if config["porechop_adatpter_trimming"] == True else lambda wildcards: config["samples"][wildcards.sample]["nanopore_path"],
    output:
        filtered_reads = results_per_sample_dir + "{sample}/1_quality_ont_reads/filtered.fastq",
#    threads: 16
    conda:
      envs_folder + "filtlong.yaml",
    message: "Executing Filtlong on {wildcards.sample}"
    params:
      filtlong_min_length = "1000", #config
      filtlong_keep_percent = "95", #config
    shell:
        "filtlong --min_length {params.filtlong_min_length} --keep_percent {params.filtlong_keep_percent} {filtlong_arguments} {input.read} > {output.filtered_reads}"

rule compress_filtlong_fastq:
    input:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/filtered.fastq",
    output:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/{sample}_filtlong.fastq.gz",
    threads: 4
    conda:
      envs_folder + "pigz.yaml",
    shell:
        "pigz --fast -c -p {threads} {input} > {output}"

rule filtlong_version:
    output:
        results_per_sample_dir + "{sample}/1_quality_ont_reads/filtlong_version.txt",
    conda:
      envs_folder + "filtlong.yaml"
    shell:
        "filtlong --version &> {output}"
