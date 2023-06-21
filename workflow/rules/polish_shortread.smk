if 'short_read_polishing' in config:
    if config["short_read_polishing"] == True or config["short_read_polishing"] == 'True':
        ruleorder: final_assembly_after_short_read_polish > final_assembly_after_medaka
    elif config["short_read_polishing"] == False or config["short_read_polishing"] == 'False':
        ruleorder: final_assembly_after_medaka > final_assembly_after_short_read_polish
else:
    ruleorder: final_assembly_after_medaka > final_assembly_after_short_read_polish


rule align_w_short_reads:
    input:
        medaka_assembly_polish = results_per_sample_dir + "{sample}/3_polished_assembly/assembly_medaka.fasta",
        #medaka_dir = results_per_sample_dir + "{sample}/3_polished_assembly/medaka",
        short_r1 =  lambda wildcards: config["samples"][wildcards.sample]["illumina_fq1_path"],
        short_r2 =  lambda wildcards: config["samples"][wildcards.sample]["illumina_fq2_path"],
    output:
        polypolish_dir = temp(directory (results_per_sample_dir + "{sample}/3_polished_assembly/polypolish")),
        polypolish_initial_file = temp(results_per_sample_dir + "{sample}/3_polished_assembly/polypolish/assembly_itr_0.fasta"),
        #polished_r1_sam = temp(results_per_sample_dir + "{sample}/3_polished_assembly/polypolish_alignments_1.sam"),
        #polished_r2_sam = temp(results_per_sample_dir + "{sample}/3_polished_assembly/polypolish_alignments_2.sam"),
    threads: 32
    conda:
      envs_folder + "polypolish.yaml"
    log: results_per_sample_dir + "{sample}/3_polished_assembly/polypolish.log"
    params:
        polypolish_maximum_iteration="5",
    shell: #use --debug to a file and grep "changed" if wc-l > 1 then proceed with next iteration else end polishing
        """
	ISNUMBER="^[0-9]+$"
        if ! [[ {params.polypolish_maximum_iteration} =~ $ISNUMBER ]] ; then
            POLYPOLISH_ITERATIONS="1"
        elif [[ {params.polypolish_maximum_iteration} == "1" ]] ; then
            POLYPOLISH_ITERATIONS="1"
        else
            ITERATIONS={params.polypolish_maximum_iteration};
            POLYPOLISH_ITERATIONS="$((ITERATIONS-1))"
        fi
        mkdir -p {output.polypolish_dir} && 
        cp {input.medaka_assembly_polish} {output.polypolish_initial_file} && 
        echo -ne "bwa " > {log} && bwa 2>&1 | grep  Version: >> {log} && 
        polypolish --version >> {log}
        echo "==========" >> {log}
        for i in `seq 0 $POLYPOLISH_ITERATIONS`; do
            bwa index {output.polypolish_dir}/assembly_itr_"${{i}}".fasta  2>&1 | tee -a {log} ;
            bwa mem -t {threads} -a {output.polypolish_dir}/assembly_itr_"${{i}}".fasta {input.short_r1} 1> {output.polypolish_dir}/polished_r1.sam  2>> {log} ;
            bwa mem -t {threads} -a {output.polypolish_dir}/assembly_itr_"${{i}}".fasta {input.short_r2} 1> {output.polypolish_dir}/polished_r2.sam  2>> {log} ;
            polypolish {output.polypolish_dir}/assembly_itr_"${{i}}".fasta {output.polypolish_dir}/polished_r1.sam {output.polypolish_dir}/polished_r2.sam 1> {output.polypolish_dir}/assembly_itr_"$((i+=1))".fasta 2>> {log};
        done
        """

rule copy_polypolished_assembly_w_short_reads:
    input:
        polypolish_dir = results_per_sample_dir + "{sample}/3_polished_assembly/polypolish",
        polypolish_initial_file = results_per_sample_dir + "{sample}/3_polished_assembly/polypolish/assembly_itr_0.fasta",
    output:
        results_per_sample_dir + "{sample}/3_polished_assembly/assembly_polypolish.fasta",
    params:
        polypolish_maximum_iteration="5",
    shell:
        """
        ISNUMBER="^[0-9]+$"
        if ! [[ {params.polypolish_maximum_iteration} =~ $ISNUMBER ]] ; then
            ITERATIONS="1"
        else
            ITERATIONS={params.polypolish_maximum_iteration}
        fi
        cp {input.polypolish_dir}/assembly_itr_"$ITERATIONS".fasta {output}
        """


rule final_assembly_after_short_read_polish:
    #sort fasta by seq length & rename: include sample name in header appended by sequential number
    input:
        results_per_sample_dir + "{sample}/3_polished_assembly/assembly_polypolish.fasta",
    output:
        final_polished = assembly_dir_all + "{sample}.fasta",
    conda:
      envs_folder + "seqkit.yaml"
    shell:
        """
        seqkit sort --by-length --reverse {input} | bioawk -v samplename={wildcards.sample} -c fastx '{{ print ">"samplename"\\n"$seq; }}'  | awk '/^>/{{$0=$0"_"(++i)}}1' > {output}
        """
#        "cp {input} {output}"


#for i in `seq 0 5`; do bwa index  assembly_itr_"$i".fasta ; bwa mem -t 16 -a assembly_itr_"$i".fasta  ${r1} > polished_r1_sam ; bwa mem -t 16 -a assembly_itr_"$i".fasta  ${r2} > polished_r2_sam; polypolish assembly_itr_"$i".fasta  polished_r1_sam polished_r2_sam --debug file_"${i}" > assembly_itr_"$((i+=1))".fasta ; done
