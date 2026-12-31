# Read coverage of the polished assembly.


rule minimap2_mapping:
    input:
        fasta=polished_assembly,
        reads=long_reads,
    output:
        bam=temp(f"{QUALITY_DIR}/{{sample}}.bam"),
    log:
        f"{QUALITY_DIR}/mapping.log",
    conda:
        "../envs/mapping.yaml"
    threads: 32
    shell:
        """
        minimap2 -a -x map-ont -t {threads} {input.fasta:q} {input.reads:q} 2> {log:q} \
            | samtools sort -@ {threads} -o {output.bam:q} - 2>> {log:q}
        """


rule run_bamtocov:
    input:
        bam=rules.minimap2_mapping.output.bam,
    output:
        table=temp(f"{QUALITY_DIR}/coverage_results.txt"),
    log:
        f"{QUALITY_DIR}/bamtocov.log",
    conda:
        "../envs/bamtocov.yaml"
    shell:
        "average-coverage.py {input.bam:q} -t -o {output.table:q} 2> {log:q}"


# BamToCov lists the contigs, and the mean of the sample in the line #Total.
rule calculate_coverage:
    input:
        table=rules.run_bamtocov.output.table,
    output:
        contigs=temp(f"{QUALITY_DIR}/coverage_contig.tsv"),
        sample=f"{QUALITY_DIR}/coverage_sample.tsv",
    log:
        f"{QUALITY_DIR}/calculate_coverage.log",
    shell:
        r"""
        {{
            awk -v OFS='\t' 'BEGIN {{print "sample", "contig_nr", "mean_coverage"}}
                NR > 1 && !/^#/ {{print "{wildcards.sample}", $1, $NF}}' {input.table:q} > {output.contigs:q}
            awk -v OFS='\t' '$1 == "#Total" {{print "{wildcards.sample}", $NF}}' \
                {input.table:q} > {output.sample:q}
        }} 2> {log:q}
        """


# ------------------------------------------------------------
# Qualimap (optional)
# ------------------------------------------------------------
rule qualimap:
    input:
        bam=rules.minimap2_mapping.output.bam,
    output:
        report_dir=directory(f"{QUALITY_DIR}/qualimap"),
    log:
        f"{QUALITY_DIR}/qualimap.log",
    conda:
        "../envs/qualimap.yaml"
    threads: 16
    resources:
        mem_mb=5120,
    params:
        args=config["qualimap_args"],
    shell:
        """
        unset DISPLAY
        qualimap bamqc -bam {input.bam:q} -nt {threads} -outdir {output.report_dir:q} \
            {params.args} &> {log:q}
        """


# Table with the name and the Qualimap folder of each sample.
rule qualimap_sample_list:
    input:
        expand(rules.qualimap.output.report_dir, sample=SAMPLES),
    output:
        table=temp(f"{ALL_DIR}/qualimap_multibamqc_input.tsv"),
    log:
        f"{ALL_DIR}/logs/qualimap_sample_list.log",
    params:
        rows=lambda wildcards, input: [
            value for row in zip(SAMPLES, map(os.path.abspath, input)) for value in row
        ],
    shell:
        r"printf '%s\t%s\n' {params.rows:q} > {output.table:q} 2> {log:q}"


rule qualimap_multibamqc:
    input:
        table=rules.qualimap_sample_list.output.table,
        reports=expand(rules.qualimap.output.report_dir, sample=SAMPLES),
    output:
        report_dir=directory(f"{ALL_DIR}/qualimap_all"),
        pdf=f"{ALL_DIR}/coverage_qualimap.pdf",
    log:
        f"{ALL_DIR}/logs/qualimap_multibamqc.log",
    conda:
        "../envs/qualimap.yaml"
    resources:
        mem_mb=5120,
    params:
        args=config["qualimap_args"],
    shell:
        """
        unset DISPLAY
        qualimap multi-bamqc -d {input.table:q} -outdir {output.report_dir:q} -outformat PDF:HTML \
            {params.args} &> {log:q}
        cp {output.report_dir:q}/report.pdf {output.pdf:q}
        """


if config["use_qualimap"]:
    TARGETS += expand(rules.qualimap.output.report_dir, sample=SAMPLES)
    if len(SAMPLES) > 1:
        TARGETS += rules.qualimap_multibamqc.output
