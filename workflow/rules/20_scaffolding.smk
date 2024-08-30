"""
Copyright (c) 2023, Mostafa Abdel-Glil (mostafa.abdelglil@fli.de)

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""


def SCAFFOLDING():
    if config["SCAFFOLDING"] == True: 
        SCAFFOLDING = [expand (rules.collect_sample_scaffolds.output[0], sample=SAMPLES_NP)]
        return SCAFFOLDING
    else: 
        return []


"""
referenceseeker
"""


rule run_referenceseeker:
    input:
        genome=assembly_dir_all + "{sample}.fasta",
        database=config["referenceseeker_database"] if config["SCAFFOLDING"] == True else [],
    output:
        raw=results_per_sample_dir + "{sample}/" + scaffolding_dir_name + "{sample}_referenceseeker.tsv",
        best_hit=results_per_sample_dir + "{sample}/" + scaffolding_dir_name + "{sample}_closest_reference.txt",
    threads: 6
    conda:
        envs_dir + "referenceseeker.yaml"
    shell:
        #{params.bidirectional}
        """
        referenceseeker --threads {threads}  {input.database} {input.genome} > {output.raw}
        if [[ -s {output.raw} || -n $(< {output.raw} tr -d '[:space:]') ]]; then #
            head -n 2 {output.raw} | 
                csvtk cut -t -f 1 -C "$" | 
                csvtk del-header -C "$" > {output.best_hit}
        else
            touch  {output.best_hit}
            echo "{output.raw} is empty or does not exist."
        fi
        """

rule retrieve_reference_fasta:
    input: 
        database=config["referenceseeker_database"] if config["SCAFFOLDING"] == True else [],
        bast_hit=rules.run_referenceseeker.output[1], 
    output: 
        temp(results_per_sample_dir + "{sample}/" + scaffolding_dir_name + "reference.fasta"), 
    shell: 
        """
        bast_hit=$(cat {input.bast_hit})
        gunzip -c {input.database}/"$bast_hit".fna.gz  > {output[0]}
        """ 
"""
Ragtag
"""

rule run_ragtag:
    input:
        reference=rules.retrieve_reference_fasta.output[0],
        sample=assembly_dir_all + "{sample}.fasta",
    output:
        results_per_sample_dir + "{sample}/" + scaffolding_dir_name + "ragtag/ragtag.scaffold.fasta",
    params:
        ragtag_dir = results_per_sample_dir + "{sample}/" + scaffolding_dir_name + "ragtag"
    conda:
        envs_dir + "scaffold.yaml"
    threads: 2
    shell:
        """
        ragtag.py scaffold {input.reference} {input.sample} -o {params.ragtag_dir} -w 
        """

rule collect_sample_scaffolds:
    input: 
        rules.run_ragtag.output[0],
    output:
        scaffolds_dir_all + "{sample}.fasta" 
    shell:
        "cp {input} {output}"

