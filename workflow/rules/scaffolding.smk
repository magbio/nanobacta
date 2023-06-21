def SCAFFOLDING():
    if config["SCAFFOLDING"] == True: 
        SCAFFOLDING = [expand (rules.collect_sample_scaffolds.output[0], sample=sample)]
        return SCAFFOLDING
    else: 
        return []
"""
referenceseeker
"""


rule run_referenceseeker:
    input:
        genome=assembly_dir_all + "{sample}.fasta",
        database=config["referenceseeker_database"],
    output:
        raw=results_per_sample_dir + "{sample}/" + scaffolding_dir_name + "{sample}_referenceseeker.tsv",
        best_hit=results_per_sample_dir + "{sample}/" + scaffolding_dir_name + "{sample}_closest_reference.txt",
    threads: 6
    conda:
        envs_folder + "referenceseeker.yaml"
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
        database=config["referenceseeker_database"],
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
        envs_folder + "scaffold.yaml"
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

