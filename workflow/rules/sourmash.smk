"""
Author: Susheel Bhanu BUSI
Affiliation: Molecular Ecology group, UKCEH
Date: [2023-09-23]
Run: snakemake -s workflow/rules/sourmash.smk --use-conda --cores 4 -rp
Latest modification:
Purpose: To run SOURMASH and screen for cryptic plasmid from Meren's group
"""


############################################
rule sourmash:
    input:
        expand(os.path.join(RESULTS_DIR, "sourmash/{sid}/unassigned_{sid}.csv"), sid=SAMPLES.index)
    output:
        touch("status/sourmash.done")


############################################
# localrules:


############################################
# Creating signatures for plasmids and metagenomes
rule plasmid_sig:
    input:
        os.path.join("data/plasmid.fna")
    output:
        os.path.join(RESULTS_DIR, "sourmash/cryptic_plasmid.zip")
    log:
        os.path.join(RESULTS_DIR, "logs/sourmash/plasmid.log")
    conda:
        os.path.join(ENV_DIR, "sourmash.yaml")
    message:
        "Generating plasmid signature"
    shell:
        "(date && sourmash sketch dna -p scaled=100,k=21,k=31,k=51 {input} --name "cryptic_plasmid" -o {output} && date) &> >(tee {log})"

rule sample_sketch:
    input:
        os.path.join(RESULTS_DIR, "assembly/{sid}/{sid}.fasta")
    output:
        os.path.join(RESULTS_DIR, "sourmash/{sid}/{sid}.sig.gz")
    log:
        os.path.join(RESULTS_DIR, "logs/sourmash/{sid}_sketch.log")
    conda:
        os.path.join(ENV_DIR, "sourmash.yaml")
    message:
        "Sketching {wildcards.sid} with Sourmash"
    shell:
        "(date && sourmash sketch dna -p k=31,abund {input} -o {output} --name {wildcards.sid} && date) &> >(tee {log})"

rule sourmash_gather:
    input:
        zip=rules.plasmid_sig.output[0],
        sample=rules.sample_sketch.output[0]
    output:
        out=os.path.join(RESULTS_DIR, "sourmash/{sid}/unassigned_{sid}.csv")
    log:
        os.path.join(RESULTS_DIR, "logs/sourmash/{sid}_gather.log")
    conda:
        os.path.join(ENV_DIR, "sourmash.yaml")
    wildcard_constraints:
        sid="|".join(SAMPLES.index)
    params:
        bp=config["sourmash"]["threshold"]
    message:
        "Searching for cryptic plasmids in {wildcards.sid}"
    shell:
        "(date && "
        "sourmash gather {input.sample} {input.zip} --save-matches $(dirname {output.out})/{wildcards.sid}_matches.zip --threshold-bp={params.bp} -o $(dirname {output.out})/{wildcards.sid}_gather.csv --output-unassigned {output.out} && "
        "date) &> >(tee {log})"
