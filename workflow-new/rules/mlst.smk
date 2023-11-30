rule mlst:
    input:
        read=results_per_sample_dir + "{sample}/1_quality_ont_reads/{sample}_filtlong.fastq.gz",
        db=config["krocus_mlst_db"],
        #taxoner= config["taxoner"]
    output:
        res= results_per_sample_dir + "{sample}/6_mlst_ont/mlst_results.tsv",
        match_reads= results_per_sample_dir + "{sample}/6_mlst_ont/mlst_reads.fastq",
    priority: 1
    conda:
      envs_folder + "krocus.yaml"
    log: results_per_sample_dir + "{sample}/6_mlst_ont/krocus.log"
    shell:
        """
        echo -ne "krocus " > {log} && krocus --version >> {log}
        krocus {input.db} {input.read} --filtered_reads_file {output.match_reads} --print_interval 9000000 -o {output.res}  2>&1 | tee -a {log}
        """
rule append_sample_name_to_mlst:
    input:
        res= results_per_sample_dir + "{sample}/6_mlst_ont/mlst_results.tsv"
    output:
        tsv = temp(results_per_sample_dir + "{sample}/6_mlst_ont/temp_mlst_results.tsv"),
    shell:
        """
        echo -ne {wildcards.sample}"\t" > {output} && cat {input} >> {output.tsv}
        """
#        "&& csvtk csv2xlsx --tabs --no-header-row {output.tsv} -o {output.excel}"
rule collect_mlst:
    input:
        res= expand(results_per_sample_dir + "{sample}/6_mlst_ont/temp_mlst_results.tsv",sample=sample)
    output:
        tsv = results_all_samples_dir + "mlst_results.tsv",
    conda:
      envs_folder + "csvtk.yaml"
    shell:
        "echo -ne "" > {output} && cat {input} > {output.tsv}"
#        "&& csvtk csv2xlsx --tabs --no-header-row {output.tsv} -o {output.excel}"

rule collect_mlst_excel:
    input:
        tsv = results_all_samples_dir + "mlst_results.tsv",
    output:
        excel = results_all_samples_dir + "mlst_results.xlsx",
    conda:
      envs_folder + "csvtk.yaml"
    shell:
        #krocus produce additional empty column at the end of the file - we will remove it
        """
        ncol=$(csvtk ncol -t {input})
        cat {input} | csvtk cut -t  -f -`echo $ncol` | csvtk add-header -t  | csvtk rename -t -f 1,2,3 -n sample,ST,kmer_coverage | csvtk rename2 -t -f -1,-2,-3 -p '.+' -r Allele | csvtk csv2xlsx --tabs  -o {output.excel}
        """
        #| csvtk cut -t  -f -`echo $ncol`
        #        ncol=$(csvtk ncol -t {input})
        #        ncol_allele=$(expr $ncol - 5)
        #        header=$(for i in `seq $ncol_allele`; do echo -ne "allele,"; done &&  echo "allele")
