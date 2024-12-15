"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""

"""
These rules aim to collect the circular status of the assembled contigs from flye output
"""


rule add_sample_name_to_flye:
    input:
        rules.copy_flye_data.output[1],
    output:
        temp(results_per_sample_dir + "{sample}/2_flye_assembly_ont/assembly_info_sum.txt"),
    conda:
        envs_dir + "csvtk.yaml"
    threads: 2
    shell:
        """
        csvtk rename -t -C $ -f "#seq_name" -n "seq_name"  {input[0]} | 
         csvtk mutate2 -t -n name -e ' "{wildcards.sample}" ' | 
         csvtk cut -t -f name,seq_name,circ. -o {output[0]}
        """


rule collect_flye_summaries:
    input:
        expand(rules.add_sample_name_to_flye.output[0], sample=SAMPLES_NP),
    output:
        temp(results_all_samples_dir + "temp_assembly_info_sum.tsv"),
    conda:
        envs_dir + "csvtk.yaml"
    threads: 2
    shell:
        """
        csvtk concat -t {input} -o {output[0]}
        """
        
rule highcov_contig:
    input:
        cov = rules.calculate_coverage.output.cov_contig,
        hcov = rules.filter_assembly_for_coverage.output.high_cov_names,
    output:
        tsv = results_per_sample_dir + "{sample}/4_quality_ont_assembly/high_coverage_contig.tsv",
    conda:
        envs_dir + "csvtk.yaml"
    shell:
        """
        csvtk grep -t -f 2 -P {input.hcov} {input.cov} > {output.tsv}
        """

rule collect_coverage_contig:
    input:
        expand(rules.highcov_contig.output, sample=SAMPLES_NP),
    output:
        tsv=temp(results_all_samples_dir + "coverage_per_contig_combined.tsv"),
    conda:
        envs_dir + "csvtk.yaml"
    shell:
        """
        csvtk concat -t {input} > {output.tsv}
        """



rule stats_contig:
    input:
        fasta = rules.final_assembly.output.final_polished,
    output:
        tsv=temp(results_per_sample_dir + "{sample}/4_genome_clean/{sample}_contigs_stats.txt"),
    conda:
        envs_dir + "data_parse.yaml"
    shell:
        """
        seqkit fx2tab -nlgH {input.fasta} | 
        csvtk  rename -t -C $ -f "#name" -n "contig_nr" | 
        csvtk mutate2 -t -n name -e ' "{wildcards.sample}" ' --at 1 | 
        csvtk sort -t -k contig_nr -o  {output.tsv}
        """


rule collect_stats_contig:
    input:
        expand(rules.stats_contig.output.tsv, sample=SAMPLES_NP),
    output:
        tsv=temp(results_all_samples_dir + "stats_contig_combined.tsv"),
    conda:
        envs_dir + "data_parse.yaml"
    shell:
        """
        csvtk concat -t {input} > {output.tsv}
        """


rule collect_coverage_contig_all:
    input:
        cov = rules.collect_coverage_contig.output.tsv,
        fasta = rules.collect_stats_contig.output.tsv, # if len(samplesheet["sample"]) > 1 else [],
        flye = rules.collect_flye_summaries.output[0], # if len(samplesheet["sample"]) > 1 else [],
    output:
        tsv=results_all_samples_dir + "coverage_per_contig.tsv",
        excel=results_all_samples_dir + "coverage_per_contig.xlsx",
    conda:
        envs_dir + "data_parse.yaml"
    shell:
        """
        if [[ $( ls {input} | wc -l ) > 1 ]]; then 
            csvtk join -t -k -f 1,2 {input} -o  {output.tsv} 
        else
            cp {input[0]} {output.tsv}
        fi
        csvtk csv2xlsx -t -f {output.tsv} -o {output.excel}
        """

# rule qualimap_highcov_contig:
#     input:
#         cov = rules.copy_qualimap_output.output.coverage_per_contig,
#         hcov = rules.filter_assembly_for_coverage.output.high_cov_names,
#     output:
#         tsv = results_per_sample_dir + "{sample}/4_quality_ont_assembly/high_coverage_contig.tsv",
#     conda:
#         envs_dir + "csvtk.yaml"
#     shell:
#         """
#         csvtk grep -t -f 2 -P {input.hcov} {input.cov} > {output.tsv}
#         """

# rule collect_qualimap_coverage_per_contig:
#     input:
#         expand(rules.qualimap_highcov_contig.output, sample=SAMPLES_NP),
#     output:
#         tsv=temp(results_all_samples_dir + "coverage_per_contig_combined.tsv"),
#     conda:
#         envs_dir + "csvtk.yaml"
#     shell:
#         """
#         csvtk concat -t {input} > {output.tsv}
#         """


# rule collect_coverage_per_contig:
#     input:
#         rules.collect_qualimap_coverage_per_contig.output.tsv,
#         rules.collect_flye_summaries.output[0] if len(samplesheet["sample"]) > 1 else [],
#     output:
#         tsv=results_all_samples_dir + "coverage_per_contig.tsv",
#         excel=results_all_samples_dir + "coverage_per_contig.xlsx",
#     conda:
#         envs_dir + "csvtk.yaml"
#     shell:
#         """
#         if [[ $( ls {input} | wc -l ) > 1 ]]; then 
#             csvtk join -t -k -f 1,2 {input} -o  {output.tsv} 
#         else
#             cp {input[0]} {output.tsv}
#         fi
#         csvtk csv2xlsx -t -f {output.tsv} -o {output.excel}
#         """


rule collect_coverage_per_sample:
    input:
        expand(
            results_per_sample_dir + "{sample}/4_quality_ont_assembly/coverage_sample.tsv",
            sample=SAMPLES_NP,
        ),
    output:
        stats=temp(results_all_samples_dir + "temp_coverage_per_sample.tsv"),
    shell:
        """
        csvtk concat -tH {input} | csvtk add-header -t -n sample,mean_coverage -o {output}
        """

# rule collect_qualimap_coverage_per_sample:
#     input:
#         expand(
#             results_per_sample_dir + "{sample}/4_quality_ont_assembly/coverage_per_sample.tsv",
#             sample=SAMPLES_NP,
#         ),
#     output:
#         stats=temp(results_all_samples_dir + "temp_coverage_per_sample.tsv"),
#     shell:
#         """
#         csvtk concat -tH {input} | csvtk add-header -t -n sample,mean_coverage,standard_deviation_coverage -o {output}
#         """


rule fasta_stats:
    input:
        fasta=expand(assembly_dir_all + "{sample}.fasta", sample=SAMPLES_NP),
    output:
        stats=temp(results_all_samples_dir + "assemblies_stats.tab"),
    conda:
        envs_dir + "seqkit.yaml"
    threads: 2
    shell:
        "seqkit stats --all  --basename --skip-err --tabular --threads  {threads}  {input.fasta} --out-file {output.stats}"


rule join_fasta_stats_with_coverage:
    input:
        stats=results_all_samples_dir + "assemblies_stats.tab",
        cov=results_all_samples_dir + "temp_coverage_per_sample.tsv",
    output:
        temp=temp(results_all_samples_dir + "temp_assemblies_stats.tsv"),
        tsv=results_all_samples_dir + "assemblies_stats.tsv",
        excel=results_all_samples_dir + "assemblies_stats.xlsx",
    conda:
        envs_dir + "csvtk.yaml"
    threads: 2
    shell:
        """
        cat {input.stats} | 
            csvtk replace -f 1 -p "(.fasta)" -r "" | 
            csvtk cut -t  -f -2,-3,-9,-10,-11,-14,-15  | 
            csvtk rename -t -f 1 -n sample  -o {output.temp}
        csvtk join -k -t -i -F -f 1  {output.temp} {input.cov} -o  {output.tsv}
        csvtk csv2xlsx --format-numbers --tabs {output.tsv} -o {output.excel}
        """
