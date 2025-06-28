"""
Author: Susheel Bhanu BUSI
Affiliation: Molecular Ecology group, UKCEH
Date: [2025-06-28]
Run: snakemake -s workflow/rules/fastq_download.smk --use-conda --cores 4 -rp
Latest modification:
Purpose: To download reads from ENA using fastq-dl
"""


############################################
# params:
samples=list(SAMPLES.index)


############################################
rule fastq_all:
    input:
        os.path.join(RESULTS_DIR, "fastq/fastq_download.done")
    output:
        touch("status/fastq_download.done")


############################################
localrules: fastq_all


############################################
# Downloading fastq files from ENA accession
rule download_fastq:
    output:
        dir=directory(os.path.join(RESULTS_DIR, "fastq")),
        dummy=os.path.join(RESULTS_DIR, "fastq/fastq_download.done")
    log:
        os.path.join(RESULTS_DIR, "logs/fastq_download/fastq_dl.log")
    conda:
        os.path.join(ENV_DIR, "fastq-dl.yaml")
    message:
        "Downloading FASTQ files for config["fastq-dl"]["accession"] using fastq-dl"
    resources:
        runtime=1440,
        mem_mb=32000
    params:
        accession=config["fastq-dl"]["accession"],
        threads=config["fastq-dl"]["threads"]
    shell:
        """
        mkdir -p {output}
        (date && fastq-dl -o {output.dir} -a {params.accession} --cpus {params.threads} --force --group-by-sample && touch {output.dummy} && date) &> {log}
        """

