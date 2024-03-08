"""
Author: Susheel Bhanu BUSI
Affiliation: Molecular Ecology group, UKCEH
Date: [2023-09-23]
Run: snakemake -s workflow/rules/integron.smk --use-conda --cores 4 -rp
Latest modification:
Purpose: To run integron_finder on prodigal genes
"""


############################################
rule integrons:
    input:
        expand(os.path.join(RESULTS_DIR, "integrons/{sid}/mysequences.summary"), sid=SAMPLES.index)
    output:
        touch("status/integron.done")


############################################
# localrules:


############################################
# Annotating the genes in assemblies
rule find_integrons:
    input:
        FAA=os.path.join(RESULTS_DIR, "prodigal/{sid}/{sid}.faa"),
        FASTA=os.path.join(RESULTS_DIR, "assembly/{sid}/{sid}.fasta")
    output:
        int1=os.path.join(RESULTS_DIR, "integrons/{sid}/mysequences.summary")
    conda:
        os.path.join(ENV_DIR, "integron.yaml")
    threads:
        config["integron"]["threads"]
    params:
        src=os.path.join(SRC_DIR, "integron_parser.py")
    log:
        os.path.join(RESULTS_DIR, "logs/integron.{sid}.log")
    wildcard_constraints:
        sid="|".join(SAMPLES.index)
    message:
        "Running integron_finder on {wildcards.sid}"
    shell:
        "(date && integron_finder --prot-file {input.FAA} --annot-parser {params.src} --outdir $(dirname {output.int1}) --cpu {threads} {input.FASTA} && date) &> >(tee {log})"

