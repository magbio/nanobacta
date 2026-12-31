# Versions of the tools used in the run, one file per tool.
USE_LRGE = not all(GENOME_SIZES.values()) and (
    (USE_FILTLONG and FILTLONG_NEEDS_SIZE)
    or ((USE_RASUSA or config["assemble_plasmids"]) and RASUSA_NEEDS_SIZE)
)

# Tool: (used in this run, environment, command)
TOOLS = {
    "nanoq": (config["READ_QUALITY"], "nanoq", "nanoq --version"),
    "porechop": (
        USE_PORECHOP,
        "porechop",
        "echo porechop_abi $(porechop_abi --version)",
    ),
    "lrge": (USE_LRGE, "lrge", "lrge --version"),
    "rasusa": (
        USE_RASUSA or config["assemble_plasmids"],
        "rasusa",
        "rasusa --version",
    ),
    "filtlong": (USE_FILTLONG, "filtlong", "filtlong --version"),
    "fastp": (
        USE_SHORT_READS or (HYBRID and config["assemble_plasmids"]),
        "fastp",
        "fastp --version",
    ),
    "flye": (True, "flye", "echo flye $(flye --version)"),
    "dnaapler": (config["ROTATION"], "dnaapler", "dnaapler --version"),
    "medaka": (config["LONG_READ_POLISH"], "medaka", "medaka --version"),
    "polypolish": (USE_POLYPOLISH, "polypolish", "polypolish --version"),
    "pypolca": (USE_SHORT_READS, "pypolca", "pypolca -V"),
    "minimap2": (True, "mapping", "echo minimap2 $(minimap2 --version)"),
    "bamtocov": (True, "bamtocov", "echo BamToCov $(bamtocov --version)"),
    "plassembler": (
        config["assemble_plasmids"],
        "plassembler",
        "plassembler --version",
    ),
}

for tool, (used, environment, version_command) in TOOLS.items():
    if used:

        rule:
            name:
                f"{tool}_version"
            output:
                f"{ALL_DIR}/versions/{tool}_version.txt",
            log:
                f"{ALL_DIR}/logs/{tool}_version.log",
            conda:
                f"../envs/{environment}.yaml"
            params:
                command=version_command,
            shell:
                "{params.command} > {output:q} 2> {log:q}"

        TARGETS.append(f"{ALL_DIR}/versions/{tool}_version.txt")
