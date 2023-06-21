"""
Friedrich-Loeffler-Institut (https://www.fli.de/), IBIZ
date: July, 21, 2022
Author: Mostafa Abdel-Glil (mostafa.abdel-glil@fli.de)
"""
import os
import tempfile
shell.executable("bash")

"""
long_reads = "{sample}/filtered/{sample}.fastq.gz" if config["params"]["filtering"]["do_filtering"] else "{sample}/trimmed/{sample}.fastq.gz" if config["params"]["trimming"]["do_trimming"] else lambda wildcards: _get_fastq(wildcards, 'long'),

#=========
assembly protocol
-> read filter -> flye/raven -> minimap2+racon+medaka+nextpolish/medaka+nextpolish ->
scheme
1. pycoQC

===results per sample==
X 1_quality_ont_reads - replace nanoplot with nanoq
X 2_flye_assembly_ont / raven_assembly_ont / ...
X 3_polished_assembly (minimap2 -> racon -> medaka -> nextpolish)
X #3_polished_assembly_ont_illumina
X 4_quality_ont_assembly (~~quast~~ + qualimap) <----------
5_resistance_and_virulence
6_mlst_ont ---------------------------------------> read based
7_clair3_snp_analysis_ont ------------------------> read based
8_prokka_annotation_ont

===results all samples===
pycoQC
"""
#configfile: "/home/mostafa.abdel/aProjects/clostridium/perfringens/Perfringens_ONT_sequencing/results/1_input_samples/2022-08-16_1939_samples_config.yaml"
#configfile: "/home/mostafa.abdel/aProjects/clostridium/perfringens/Perfringens_ONT_sequencing/results_lsk112_r10/1_input_samples/2022-07-22_1614_samples_lsk112_r10.yaml"
configfile: "/home/mostafa.abdel/aProjects/git/nanobacta/2023-06-11_1801_samples_config.yaml"


#configfile: "/home/mostafa.abdel/aProjects/clostridium/perfringens/Perfringens_ONT_sequencing/results/1_input_samples/settings_config.yaml"
#"/home/mostafa.abdel/aProjects/clostridium/perfringens/Perfringens_ONT_sequencing/results_lsk109_r9/1_input_samples/2022-07-22_1614_samples_lsk109-110_r9.yaml"
#112

working_dir=config['working_dir']
snakemake_folder=config['snakemake_folder']
sample=config["samples"]# if config["samples"] else ""
#hybrid_sample=config["hybrid_samples"] if config["hybrid_samples"] else ""
#genome=config["genome"] if config["genome"] else ""


raw_data_dir= working_dir + "1_input_samples/"
results_per_sample_dir= working_dir + "2_results_per_sample/"
results_all_samples_dir= working_dir + "3_results_all_samples/"
assembly_dir_all= results_all_samples_dir + "assembly_fasta/"
reports_dir= working_dir + "4_all_reports/"
temporary_todelete= results_all_samples_dir + "temporary_todelete/"

#scripts_paths
bin_dir= snakemake_folder + "../scripts/",
envs_folder= snakemake_folder + "../envs/"#
rules_folder= snakemake_folder + "workflow/rules/"#

#variables
#arguments =["sequencing_summary", "nanoplot_arguments", "porechop_args", "filtlong_arguments", "flye_arguments", "medaka_model", "qualimap_arguments"]
#for x in arguments:
#    if x in config:
#        x=config["porechop_args"]
#        print(x)
#    else:
#        x=""
#        print(x)
#pycoQC

if "barcode_alignment" in config:
    barcode_alignment= "-b" + config["barcode_alignment"]
else:
    barcode_alignment=""
if "sequencing_summary" in config:
    sequencing_summary= config["sequencing_summary"]
else:
    sequencing_summary=""
if "nanoplot_arguments" in config:
    nanoplot_arguments= config["nanoplot_arguments"]
else:
    nanoplot_arguments= ""
if "porechop_args" in config:
    porechop_args= config["porechop_args"]
else:
    porechop_args= ""
if "filtlong_arguments" in config:
    filtlong_arguments= config["filtlong_arguments"]
else:
    filtlong_arguments= ""
#Flye
if "flye_arguments" in config:
    flye_arguments= config["flye_arguments"]
else:
    flye_arguments= ""
#
if "medaka_model" in config:
    medaka_model= config["medaka_model"]
else:
    medaka_model= "r941_min_sup_g507" #, medaka_model= "r941_min_sup_g507" #r104_e81_sup_g610,
if "qualimap_arguments" in config:
    qualimap_arguments= config["qualimap_arguments"]
else:
    qualimap_arguments= ""


include: snakemake_folder + "ont_quality.smk"
include: snakemake_folder + "assembly_ont.smk"
include: snakemake_folder + "polish_longread.smk"
include: snakemake_folder + "polish_shortread.smk"
include: snakemake_folder + "assembly_quality.smk"
include: snakemake_folder + "mlst.smk"



#SOFTWARE_VERSIONS = expand (results_per_sample_dir + "{sample}/software_versions.txt", sample =sample)
PYCOQC = results_all_samples_dir + "pycoQC.html"
FASTP= expand( results_per_sample_dir + "{sample}/1_quality_ont_reads/fastp.html", sample=sample)
COMPRESS_FASTQ= expand( results_per_sample_dir + "{sample}/1_quality_ont_reads/{sample}_filtlong.fastq.gz", sample=sample)
NANOPLOT= expand( results_per_sample_dir + "{sample}/1_quality_ont_reads/NanoPlot/NanoStats.txt", sample=sample)
NANOQ= results_all_samples_dir + "ont_reads_stats.xlsx"
#expand( results_per_sample_dir + "{sample}/1_quality_ont_reads/fastq_stats.txt", sample=sample)
ASSEMBLY_FLYE= expand( results_per_sample_dir + "{sample}/2_flye_assembly_ont/flye_assembly.fasta", sample=sample)
ASSEMBLY_RAVEN= expand( results_per_sample_dir + "{sample}/2_raven_assembly_ont/raven_assembly.fasta", sample=sample)
ASSEMBLY_POLISH = expand( results_per_sample_dir + "{sample}/3_polished_assembly/assembly_medaka.fasta", sample=sample)
ASSEMBLY=[expand( assembly_dir_all + "{sample}.fasta", sample=sample)],
QUALIMAP = [expand( results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap_genome_results.txt", sample=sample), results_all_samples_dir + "coverage_qualimap.pdf", results_all_samples_dir + "coverage_per_contig.xlsx"]
FASTASTATS = results_all_samples_dir + "assemblies_stats.xlsx",
#PANGENOME= [results_all_samples_dir + "roary_results/pan_genome_reference.fa",
#results_all_samples_dir + "roary_results/pangenome_frequency.png", results_all_samples_dir + "roary_results/pan.svg"]
MLST = results_all_samples_dir + "mlst_results.xlsx"
#REPORT = reports_dir + "clostyper_report.html"

#master rule
rule all:
    input:  COMPRESS_FASTQ, QUALIMAP, ASSEMBLY, FASTASTATS, NANOQ, #MLST,FASTP, NANOPLOT,ASSEMBLY_RAVEN, ASSEMBLY_POLISH, SOFTWARE_VERSIONS, ### PYCOQC, ASSEMBLY_FLYE, ASSEMBLY_RAVEN,  ASSEMBLY_RACON #FASTASTATS,
if config["assembly_software"] == "flye":
    ruleorder: proceed_with_flye_assembly > proceed_with_raven_assembly
    ruleorder: flye_version > raven_version
elif config["assembly_software"] == "raven":
    ruleorder: proceed_with_raven_assembly > proceed_with_flye_assembly
    ruleorder: raven_version > flye_version

if 'skip_racon' in config:
    if config["skip_racon"] == True or config["skip_racon"] == 'True':
        ruleorder: medaka_input_skip_racon  > medaka_input_from_racon
    elif config["skip_racon"] == False or config["skip_racon"] == 'False':
        ruleorder: medaka_input_from_racon > medaka_input_skip_racon
else: #donot skip
    ruleorder: medaka_input_from_racon > medaka_input_skip_racon


if 'short_read_polishing' in config:
    if config["short_read_polishing"] == True or config["short_read_polishing"] == 'True':
        ruleorder: final_assembly_after_short_read_polish > final_assembly_after_medaka
    elif config["short_read_polishing"] == False or config["short_read_polishing"] == 'False':
        ruleorder: final_assembly_after_medaka > final_assembly_after_short_read_polish
else:
    ruleorder: final_assembly_after_medaka > final_assembly_after_short_read_polish


"""
collect_all versions
"""
rule collect_all_versions:
    input:
        pycoqc = working_dir + "pycoQC_version.txt",
        fastp = working_dir + "fastp_version.txt",
        porechop = working_dir + "porechop_version.txt",
        nanoplot = working_dir + "nanoplot_version.txt",
        filtlong= working_dir + "filtlong_version.txt",
        assembly =working_dir + "assembly_version.txt",
        medaka = working_dir + "medaka_version.txt",
    output:
        tool_version_per_sample = results_per_sample_dir + "{sample}/software_versions.txt",
#        tool_version_all = working_dir + "software_versions.txt",
    shell:
        """
        echo -ne "software version\n" >  {output.tool_version_per_sample} && cat {input} >> {output.tool_version_per_sample}
        """
#, working_dir + "software_versions.txt"]
#        echo -ne "software version\n" >  {output.tool_version_all} && cat {input} >> {output.tool_version_all}

"""
CREDITS and THANKS:
#
https://github.com/EichlerLab/ONT_pipelines/blob/master/workflow/rules/variant_calling.smk

#
https://stackoverflow.com/questions/51362210/snakemake-optional-input-for-rules
https://groups.google.com/g/snakemake/c/qX7RfXDTDe4
https://www.biostars.org/p/432785/
https://www.biostars.org/p/262683/
https://gitlab.com/m-unlock/cwl

##
https://pubmed.ncbi.nlm.nih.gov/20093474/
https://bactopia.github.io/data/resources/2020-niaid-bactopia-staphopia.pdf
"""
