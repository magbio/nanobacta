"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""


contaminated_sequences = os.path.join(workflow_dir, "data/DCS.fa")


rule clean_assemblies_from_dcs:
    input:
        contig=which_assembly(),
        db=contaminated_sequences,
    output:
        bam=temp(results_per_sample_dir + "{sample}/4_genome_clean/{sample}_map.bam"),
        clean=results_per_sample_dir + "{sample}/4_genome_clean/{sample}_clean.fasta",
        contam=results_per_sample_dir + "{sample}/4_genome_clean/{sample}_dcs.fasta",
        contam_contig_names=results_per_sample_dir + "{sample}/4_genome_clean/{sample}_dcs.txt",
    conda:
        envs_dir + "mapping.yaml"
    params:
        minimap2_params = ""  
    log:
        results_per_sample_dir + "{sample}/4_genome_clean/filtering.log",
    shell:
        """
        minimap2 -a -x asm5 --secondary=no -t {threads} {params.minimap2_params} {input.db} {input.contig} 2>>{log} | 
            samtools view -bhS -@ {threads} -o {output.bam}

        samtools view -h -@{threads} -F 4 {output.bam} | 
            samtools sort -@ {threads} | 
            samtools fastq -@ {threads}  | 
            seqkit fq2fa | seqkit seq -M 5000 -o {output.contam} #the maximum contig length to consider contamination is 5000
        
        seqkit seq -n {output.contam} -o {output.contam_contig_names}

        seqkit grep -v -n -f {output.contam_contig_names} {input.contig} -o {output.clean}
        """

rule filter_assembly_for_coverage:
    input:
        contig=rules.clean_assemblies_from_dcs.output.clean,
        coverage=rules.copy_qualimap_output.output.coverage_per_contig,
        contam_contig_names = rules.clean_assemblies_from_dcs.output.contam_contig_names,
    output:
        high_cov_fasta=results_per_sample_dir + "{sample}/4_genome_clean/{sample}_highcov.fasta",
        high_cov_names=results_per_sample_dir + "{sample}/4_genome_clean/{sample}_highcov.txt",
    conda:
        envs_dir + "mapping.yaml"
    params: 
        coverage_cutoff=str(config["coverage_cutoff"]) if config["coverage_cutoff"] else "0",
        length_cutoff=str(config["length_cutoff"]) if config["length_cutoff"] else "0"
    shell:
        """
        csvtk filter2 -t -f ' $mean_coverage > {params.coverage_cutoff} ' {input.coverage} | 
        csvtk cut -t -f contig_nr | csvtk grep -tH  -v -P {input.contam_contig_names} | csvtk del-header  -o {output.high_cov_names}

        seqkit grep -f {output.high_cov_names} {input.contig} | seqkit seq -m {params.length_cutoff} -o {output.high_cov_fasta}
        """

rule final_assembly:
    input:
        which_assembly()
        if not config["clean_assemblies"]
        else rules.filter_assembly_for_coverage.output.high_cov_fasta,
    output:
        final_polished=assembly_dir_all + "{sample}.fasta",
    shell:
        "cp {input} {output}"
