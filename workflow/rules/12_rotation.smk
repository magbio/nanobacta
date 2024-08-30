
"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""

"""
Rotate assembly with dnaapler
"""

def rotate_genome_input():
    if config["SHORT_READ_POLISH"] == True: 
        return rules.polish_w_pypolca.output.assembly 
    elif config["LONG_READ_POLISH"] == True: 
        return rules.run_medaka_polish.output.medaka_assembly_polish 
    else:
        return rules.copy_flye_data.output.flye_final_assembly

rule noncircular_contigs: 
    input:
        rules.copy_flye_data.output[1],
    output:
        results_per_sample_dir + "{sample}/4_genome_rotation/noncircular_contigs.tsv",
    conda:
        envs_dir + "csvtk.yaml"
    shell:
        """
        csvtk filter2 -t -C $ -f '$4== "N" ' {input} -o {output}
        """

rule rotate_genome:
    input:
        rotate_genome_input(),
        rules.noncircular_contigs.output[0],
    output:
        dir = temp(directory(results_per_sample_dir + "{sample}/tmp_rotation")),
        contigs= results_per_sample_dir + "{sample}/4_genome_rotation/{sample}.fasta",
        summary= results_per_sample_dir + "{sample}/4_genome_rotation/{sample}.reorientation_summary.tsv"
    threads: 16
    conda:
        envs_dir + "dnaapler.yaml"
    log: results_per_sample_dir + "{sample}/4_genome_rotation/dnaapler.log"
    params:
        options = "--force "
    shell:
        """
        dnaapler all {params.options} \
        --prefix {wildcards.sample} \
        --output {output.dir} \
        --threads {threads} \
        --ignore {input[1]} \
        --input {input[0]} 2>&1 | tee {log} >/dev/null
  
        cp {output.dir}/{wildcards.sample}_reoriented.fasta {output.contigs} 
        cp {output.dir}/{wildcards.sample}_all_reorientation_summary.tsv {output.summary}
        """


