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
        expand(os.path.join(RESULTS_DIR, "integrons/int1/{sid}/{sid}_int1.txt"), sid=SAMPLES.index), 
        expand(os.path.join(RESULTS_DIR, "integrons/int1/{sid}/{sid}_int1_cov.txt"), sid=SAMPLES.index)
#        expand(os.path.join(RESULTS_DIR, "integrons/{sid}/mysequences.summary"), sid=SAMPLES.index)
    output:
        touch("status/integron.done")


############################################
# localrules:


############################################
# Annotating the integron genes in assemblies
rule find_int1:
    input:
        FASTA=os.path.join(RESULTS_DIR, "assembly/{sid}/{sid}.fasta"),
        HMM=os.path.join(SUBMODULES, "int1/hmm_model_integron/intI.hmm")
    output:
        int1=os.path.join(RESULTS_DIR, "integrons/int1/{sid}/{sid}_int1.txt")
    conda:
        os.path.join(ENV_DIR, "hmm.yaml")
    log:
        os.path.join(RESULTS_DIR, "logs/integron/int1/{sid}.log")
    wildcard_constraints:
        sid="|".join(SAMPLES.index)
    message:
        "Finding the int1 genes in {wildcards.sid}"
    shell:
        "(date && nhmmscan --noali --notextw --tblout {output.int1} {input.HMM} {input.FASTA} && date) &> >(tee {log})"

rule int1_coverage:
    input:
        int1=rules.find_int1.output.int1,
        cov=os.path.join(RESULTS_DIR, "coverage/{sid}/{sid}_depth.txt")
    output:
        df=os.path.join(RESULTS_DIR, "integrons/int1/{sid}/{sid}_int1_cov.txt")
    conda:
        os.path.join(ENV_DIR, "r_env.yaml")
    log:
        os.path.join(RESULTS_DIR, "logs/integron/int1/{sid}_cov.log")
    wildcard_constraints:
        sid="|".join(SAMPLES.index)
    message:
        "Merging int1 and coverage for {wildcards.sid}"
    script:
        os.path.join(SRC_DIR, "int1_cov.R")
    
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

