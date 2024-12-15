"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""


def which_assembly():
    if config["SHORT_READ_POLISH"] == True:
        return rules.polish_w_pypolca.output.assembly
    elif config["LONG_READ_POLISH"] == True:
        return rules.run_medaka_polish.output.medaka_assembly_polish
    elif config["ROTATION"] == True:
        return rules.rotate_genome.output.contigs
    else:
        return rules.copy_flye_data.output.flye_final_assembly


def ONT_ASSEMBLY_QUALITY():
    ONT_ASSEMBLY_QUALITY = [results_all_samples_dir + "assemblies_stats.xlsx"]
    ONT_ASSEMBLY_QUALITY += [rules.collect_coverage_contig_all.output]
    ONT_ASSEMBLY_QUALITY += [rules.bamtocov_version.output]
    if config["use_qualimap"] == True:  
        # collect qualimap results with multi-bamqc only if more than one sample is analysed
        if len(samplesheet["sample"]) > 1:
            ONT_ASSEMBLY_QUALITY += [results_all_samples_dir + "coverage_qualimap.pdf"]
    return ONT_ASSEMBLY_QUALITY



"""
Assembly quality check
qualimap (mapping with minimap2 then qualimap)
"""

rule minimap2_mapping:
    input:
        read= assembly_input(), #lambda wildcards: get_nanopore_fastq(wildcards),
        assembly=which_assembly(),
    output:
        mapping_bam=temp(results_per_sample_dir + "{sample}/4_quality_ont_assembly/{sample}.bam"),
    threads: 32
    log:
        results_per_sample_dir + "{sample}/4_quality_ont_assembly/mapping.log",
    conda:
        envs_dir + "mapping.yaml"
    shell:
        """
        minimap2 -t {threads} -ax map-ont {input.assembly} {input.read}  2>>{log} | 
            samtools view -hb -@ {threads} | 
            samtools sort -@ {threads} -o {output.mapping_bam}
        """

rule calculate_coverage:
    input:
        mapping_bam=rules.minimap2_mapping.output.mapping_bam,
    output:
        cov=temp(results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/coverage_results.txt"),
        cov_contig=temp(results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/coverage_contig.tsv"),
        cov_sample=results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/coverage_sample.tsv",
    conda:
        envs_dir + "bamtocov.yaml"
    shell:
        r""" 
        average-coverage.py {input.mapping_bam} -t -o {output.cov}
        cat {output.cov} | 
            csvtk rename -t -f 1,2 -n contig_nr,mean_coverage | 
            csvtk mutate2 -t -e " '{wildcards.sample}' " -n sample --at 1 |
            csvtk sort -t -k contig_nr -o {output.cov_contig}
        
        cat {output.cov} | grep "#Total" | sed -e 's/#Total/{wildcards.sample}/' > {output.cov_sample}
        """

rule bamtocov_version:
    output:
        version= results_all_samples_dir + "versions/bamtocov_version.txt",
    conda:
        envs_dir + "bamtocov.yaml"
    shell:
        "bamtocov -h | grep BamToCov &> {output}"

rule qualimap:
    input:
        mapping_bam=rules.minimap2_mapping.output.mapping_bam,
    output:
        qualimap_dir=directory(results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap"),
        qualimap_stats_results=results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/qualimap/genome_results.txt",
        qualimap_html_report=results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/qualimap/qualimapReport.html",
    threads: 32
    conda:
        envs_dir + "qualimap.yaml"
    log:
        results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap.log",
    params:
        qualimap_args=config["qualimap_args"],
    resources:
        mem_mb=4096,
    shell:
        """ 
        qualimap bamqc -bam {input.mapping_bam} \
            -nt {threads} \
            -outdir  {output.qualimap_dir} {params.qualimap_args} 2>&1 {log}
        """


rule copy_qualimap_output:
    input:
        qualimap_stats_results=results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/qualimap/genome_results.txt",
    output:
        qualimap_stats_results=results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/qualimap_genome_results.txt",
        coverage_per_contig=results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/coverage_per_contig.tsv",
        coverage_per_sample=results_per_sample_dir
        + "{sample}/4_quality_ont_assembly/coverage_per_sample.tsv",
    conda:
        envs_dir + "csvtk.yaml"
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


rule create_qualimap_multibamqc_input:
    input:
        qualimap_dir=results_per_sample_dir + "{sample}/4_quality_ont_assembly/qualimap",
    output:
        qualimap_multibamqc_input=temp(
            results_all_samples_dir + "{sample}_qualimap_multibamqc_input.tsv"
        ),
    shell:
        """
        echo -ne {wildcards.sample}"\t"{input.qualimap_dir}"\n" > {output.qualimap_multibamqc_input}
        """


rule create_qualimap_multibamqc_input2:
    input:
        expand(
            results_all_samples_dir + "{sample}_qualimap_multibamqc_input.tsv", sample=SAMPLES_NP
        ),
    output:
        temp(results_all_samples_dir + "qualimap_multibamqc_input.tsv"),
    shell:
        """
        echo -ne "" > {output} && cat {input} > {output}
        """


rule qualimap_multibamqc:
    input:
        results_all_samples_dir + "qualimap_multibamqc_input.tsv",
    output:
        qualimap_all_dir=directory(results_all_samples_dir + "qualimap_all"),
        qualimap_all_file=results_all_samples_dir + "qualimap_all/multisampleBamQcReport.html",
        qualimap_all_pdf=results_all_samples_dir + "qualimap_all/report.pdf",
    threads: 32
    conda:
        envs_dir + "qualimap.yaml"
    log:
        results_all_samples_dir + "qualimap_all/qualimap.log",
    params:
        qualimap_args=config["qualimap_args"] if config["qualimap_args"] is not None else '',
    resources:
        mem_mb=4096,
    shell:
        """
        qualimap multi-bamqc  -d {input} \
            -outdir {output.qualimap_all_dir} \
            -outformat PDF:HTML {params.qualimap_args} 2>&1 {log}
        """


rule copy_qualimap_multibamqc_report:
    input:
        results_all_samples_dir + "qualimap_all/report.pdf",
    output:
        results_all_samples_dir + "coverage_qualimap.pdf",
    shell:
        """
        cp {input} {output}
        """
