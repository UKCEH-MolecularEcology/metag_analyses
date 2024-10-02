"""
Author: Susheel Bhanu BUSI & Amy Thorpe
Affiliation: Molecular Ecology group, UKCEH
Date: [2024-10-02]
Run: snakemake -s workflow/rules/antismash.smk --use-conda --cores 64 -rp
Latest modification:
Purpose: To run antiSMASH on MAGs
"""

MAGS=glob_wildcards(os.path.join(DATA_DIR, "mags/{mags}.fa")).mags


############################################
rule antismash:
    input:
        lambda wildcards: glob.glob(os.path.join(RESULTS_DIR, "antismash/*/knownclusterblastoutput.txt"))
    output:
        touch("status/antismash.done")


############################################
localrules: 


############################################
rule download_antismash_db:
    output:
        done = os.path.join(RESULTS_DIR, "antismash/db_downloaded.done")
    log:
        out = os.path.join(RESULTS_DIR, "logs/antismash/setup.log")
    conda:
        os.path.join(ENV_DIR, "antismash.yaml")
    message:
        "Downloading DBs for antiSMASH"
    shell:
        "(date && download-antismash-databases && "
        "touch {output.done} && date) &> >(tee {log})"

# antiSMASH 
rule bins_antismash:
    input:
        mags=os.path.join(RESULTS_DIR, "bins/all_finalbins")
    output:
        os.path.join(RESULTS_DIR, "antismash/{i}/knownclusterblastoutput.txt")
    conda:
        os.path.join(ENV_DIR, "antismash.yaml")
    threads:
        config['antismash']['threads']
    log:
        os.path.join(RESULTS_DIR, "logs/antismash.{i}.log")
    message:
        "Running antiSMASH for all MAGS"
    shell:
        "(date && antismash --cpus {threads} --genefinding-tool prodigal --fullhmmer --pfam2go --asf --cb-knownclusters --clusterhmmer --cf-create-clusters {input} --output-dir $(dirname {output}) && "
        "date) &> >(tee {log})"

