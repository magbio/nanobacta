"""
Assembly quality check
qualimap (mapping with minimap2 then qualimap)
TODO if only one sample is processed skip running qualimap- consequently edit the rule join_fasta_stats_with_coverage
"""


# lambda wildcards: config["samples"][wildcards.sample]["nanopore_path"]


def ONT_ASSEMBLY_QUALITY():
    if config["ONT_ASSEMBLY_QUALITY"] == True:
        ONT_ASSEMBLY_QUALITY = [results_all_samples_dir + "assemblies_stats.xlsx"]
        ONT_ASSEMBLY_QUALITY += [rules.collect_qualimap_coverage_per_contig.output]
        #collect qualimap results with multi-bamqc only if more than one sample is analysed
        if len(config["samples"]) > 1:
             ONT_ASSEMBLY_QUALITY += [results_all_samples_dir + "coverage_qualimap.pdf"]
        return ONT_ASSEMBLY_QUALITY
    else:
        return []

if "qualimap_arguments" in config:
    qualimap_arguments= config["qualimap_arguments"]
else:
    qualimap_arguments= ""

rule minimap2_mapping:
    input:
        read =  lambda wildcards: config["samples"][wildcards.sample]["nanopore_path"],
        final_polished = assembly_dir_all + "{sample}.fasta",
    output:
        mapping_bam = temp(results_per_sample_dir + "{sample}/4_quality_ont_assembly/{sample}.bam"),
    threads: 32
    conda:
        envs_folder + "mapping.yaml"
#    log: results_per_sample_dir + "{sample}/4_quality_ont_assembly/minimap2.log"
    params:
#        medaka_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/medaka")),
    shell:
        "minimap2 -t {threads} -ax map-ont {input.final_polished} {input.read} | samtools view -hb -@ {threads} | samtools sort -@ {threads} -o {output.mapping_bam}"

rule qualimap:
    input:
        mapping_bam = results_per_sample_dir + "{sample}/4_quality_ont_assembly/{sample}.bam",
    output:
        qualimap_dir = directory(results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap"),
        qualimap_stats_results = results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap/genome_results.txt",
        qualimap_html_report = results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap/qualimapReport.html",
    threads: 32
    conda:
        envs_folder + "qualimap.yaml"
    log: results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap.log"
    params:
#        medaka_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/medaka")),
    shell:
        " qualimap bamqc -bam {input.mapping_bam} -nt {threads} -outdir  {output.qualimap_dir} {qualimap_arguments} 2>&1 | tee -a {log}"

rule copy_qualimap_output:
    input:
        qualimap_stats_results = results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap/genome_results.txt",
    output:
        qualimap_stats_results = results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap_genome_results.txt",
        coverage_per_contig = results_per_sample_dir + "{sample}/4_quality_ont_assembly/coverage_per_contig.tsv",
        coverage_per_sample = results_per_sample_dir + "{sample}/4_quality_ont_assembly/coverage_per_sample.tsv",
    conda:
      envs_folder + "csvtk.yaml"
    shell:
        """
        cp {input.qualimap_stats_results} {output.qualimap_stats_results}
        cat {input.qualimap_stats_results} | sed -e '1,/>>>>>>> Coverage per contig/ d' | 
            csvtk cut -t  -f -1 | 
            csvtk -t add-header -n contig_nr,contig_length,mapped_bases,mean_coverage,standard_deviation | 
            csvtk mutate2 -t -e " '{wildcards.sample}' " -n sample | 
            csvtk cut -t  -f sample,contig_nr,contig_length,mapped_bases,mean_coverage,standard_deviation > {output.coverage_per_contig}
        echo -ne {wildcards.sample}"\t" > {output.coverage_per_sample}  && cat {input.qualimap_stats_results} | sed -n 's/mean coverageData = *//p;s/std coverageData = *//p' | csvtk transpose -t | csvtk rename2 -t -T -F -f "*" -p " " -r "" >> {output.coverage_per_sample}
        """

rule collect_qualimap_coverage_per_contig:
    input:
        expand(results_per_sample_dir + "{sample}/4_quality_ont_assembly/coverage_per_contig.tsv", sample=sample),
    output:
        tsv =results_all_samples_dir + "coverage_per_contig.tsv",
        excel =results_all_samples_dir + "coverage_per_contig.xlsx",
        svg =results_all_samples_dir + "contig_with_low_coverage.svg",
    conda:
      envs_folder + "csvtk.yaml"
    shell:
        """
        csvtk concat -t {input} > {output.tsv}
        cat {output.tsv} |  csvtk csv2xlsx --tabs  -o {output.excel}
        cat {output.tsv} | csvtk filter -t -f "mean_coverage<30" | csvtk -t plot line -x contig_length -y mean_coverage  --title "Contigs with read depth < 30-fold" --scatter --legend-top -g contig_nr -o {output.svg}
        """
rule collect_qualimap_coverage_per_sample:
    input:
        expand(results_per_sample_dir + "{sample}/4_quality_ont_assembly/coverage_per_sample.tsv",sample=sample),
    output:
        stats = temp(results_all_samples_dir + "temp_coverage_per_sample.tsv"),
    shell:
        """
        csvtk concat -tH {input} | csvtk add-header -t -n sample,mean_coverage,standard_deviation_coverage -o {output}
        """
rule create_qualimap_multibamqc_input:
    input:
        qualimap_dir = results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap",
    output:
        qualimap_multibamqc_input = temp(results_all_samples_dir + "{sample}_qualimap_multibamqc_input.tsv"),
    shell:
        """
        echo -ne {wildcards.sample}"\t"{input.qualimap_dir}"\n" > {output.qualimap_multibamqc_input}
        """

rule create_qualimap_multibamqc_input2:
    input:
        expand(results_all_samples_dir + "{sample}_qualimap_multibamqc_input.tsv",sample=sample)
    output:
        temp(results_all_samples_dir + "qualimap_multibamqc_input.tsv"),
    shell:
        "echo -ne "" > {output} && cat {input} > {output}"

rule qualimap_multibamqc:
    input:
        results_all_samples_dir + "qualimap_multibamqc_input.tsv",
    output:
        qualimap_all_dir = directory(results_all_samples_dir + "qualimap_all"),
        qualimap_all_file = results_all_samples_dir + "qualimap_all/multisampleBamQcReport.html",
        qualimap_all_pdf = results_all_samples_dir + "qualimap_all/report.pdf"
    threads: 32
    conda:
        envs_folder + "qualimap.yaml"
    log: results_all_samples_dir + "qualimap_all/qualimap.log"
    shell:
        "qualimap multi-bamqc  -d {input} -outdir {output.qualimap_all_dir} -outformat PDF:HTML {qualimap_arguments} 2>&1 | tee -a {log}"

rule copy_qualimap_multibamqc_report:
    input:
        results_all_samples_dir + "qualimap_all/report.pdf"
    output:
        results_all_samples_dir + "coverage_qualimap.pdf"
    params:
#        medaka_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/medaka")),
    shell:
        "cp {input} {output}"
"""
stats fasta
"""
rule fasta_stats:
    input:
        fasta = expand( assembly_dir_all + "{sample}.fasta", sample=sample),
    output:
        stats = temp(results_all_samples_dir + "assemblies_stats.tab"),
    conda:
        envs_folder + "seqkit.yaml"
    threads: 2
    shell:
        "seqkit stats --all  --basename --skip-err --tabular --threads  {threads}  {input.fasta} --out-file {output.stats}"

rule join_fasta_stats_with_coverage:
    input:
        stats = results_all_samples_dir + "assemblies_stats.tab",
        cov = results_all_samples_dir + "temp_coverage_per_sample.tsv",
    output:
        temp= temp(results_all_samples_dir + "temp_assemblies_stats.tsv"),
        tsv= results_all_samples_dir + "assemblies_stats.tsv",
        excel= results_all_samples_dir + "assemblies_stats.xlsx",
    conda:
        envs_folder + "csvtk.yaml"
    threads: 2
    shell:
        """
        cat {input.stats} | 
            csvtk replace -f 1 -p "(.fasta)" -r "" | 
            csvtk cut -t  -f -2,-3,-9,-10,-11,-14,-15  | 
            csvtk rename -t -f 1 -n sample  -o {output.temp}
        csvtk join -k -t -i -F -f 1  {output.temp} {input.cov} -o  {output.tsv}
        csvtk csv2xlsx --tabs {output.tsv} -o {output.excel}
        """
