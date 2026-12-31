# Removal of the ONT control strand, and of short contigs and contigs with low coverage.
# The DNA control strand (DCS) is a 3.6 kb fragment of phage lambda that some library kits add as a
# positive control.


rule map_contigs_to_dcs:
    input:
        fasta=polished_assembly,
        dcs=workflow.source_path("../data/DCS.fa"),
    output:
        paf=temp(f"{CLEAN_DIR}/{{sample}}_dcs.paf"),
    log:
        f"{CLEAN_DIR}/map_contigs_to_dcs.log",
    conda:
        "../envs/mapping.yaml"
    shell:
        "minimap2 -x asm5 --secondary=no -t {threads} {input.dcs:q} {input.fasta:q} > {output.paf:q} 2> {log:q}"


# Contigs that consist of DCS to at least half of their length. This also finds contigs with several
# DCS copies, and keeps chromosomes and plasmids that contain a lambda-like region.
rule find_dcs_contigs:
    input:
        paf=rules.map_contigs_to_dcs.output.paf,
    output:
        names=f"{CLEAN_DIR}/{{sample}}_dcs.txt",
    log:
        f"{CLEAN_DIR}/find_dcs_contigs.log",
    params:
        min_percent=50,
    shell:
        r"""
        awk -F '\t' '{{size[$1] = $2; dcs[$1] += $4 - $3}}
            END {{for (contig in dcs) if (100 * dcs[contig] >= {params.min_percent} * size[contig]) print contig}}' \
            {input.paf:q} > {output.names:q} 2> {log:q}
        """


rule clean_assemblies_from_dcs:
    input:
        fasta=polished_assembly,
        names=rules.find_dcs_contigs.output.names,
    output:
        fasta=f"{CLEAN_DIR}/{{sample}}_clean.fasta",
        dcs=f"{CLEAN_DIR}/{{sample}}_dcs.fasta",
    log:
        f"{CLEAN_DIR}/clean_assemblies_from_dcs.log",
    conda:
        "../envs/tables.yaml"
    shell:
        """
        seqkit grep -f {input.names:q} {input.fasta:q} -o {output.dcs:q} 2> {log:q}
        seqkit grep -v -f {input.names:q} {input.fasta:q} -o {output.fasta:q} 2>> {log:q}
        """


# The two cutoffs always apply, also if the DCS contigs are kept.
rule filter_assembly_for_coverage:
    input:
        fasta=(
            rules.clean_assemblies_from_dcs.output.fasta
            if config["clean_assemblies"]
            else polished_assembly
        ),
        coverage=rules.calculate_coverage.output.contigs,
    output:
        fasta=f"{CLEAN_DIR}/{{sample}}_highcov.fasta",
        names=f"{CLEAN_DIR}/{{sample}}_highcov.txt",
    log:
        f"{CLEAN_DIR}/filter_assembly_for_coverage.log",
    conda:
        "../envs/tables.yaml"
    params:
        min_coverage=config["coverage_cutoff"],
        min_length=config["length_cutoff"],
    shell:
        r"""
        awk -F '\t' 'NR > 1 && $3 >= {params.min_coverage} {{print $2}}' {input.coverage:q} > {output.names:q}
        seqkit grep -f {output.names:q} {input.fasta:q} 2> {log:q} \
            | seqkit seq -m {params.min_length} -o {output.fasta:q} 2>> {log:q}
        """


rule final_assembly:
    input:
        fasta=rules.filter_assembly_for_coverage.output.fasta,
    output:
        fasta=f"{ALL_DIR}/0_final_assembly/{{sample}}.fasta",
    log:
        f"{CLEAN_DIR}/final_assembly.log",
    shell:
        "cp {input.fasta:q} {output.fasta:q} 2> {log:q}"


TARGETS += expand(rules.final_assembly.output.fasta, sample=SAMPLES)
