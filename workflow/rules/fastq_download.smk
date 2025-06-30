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
        os.path.join(RESULTS_DIR, "fastq/fastq_download.done"),
        "status/concat_fastq.done",
        os.path.join(RESULTS_DIR, "sample.tsv")
    output:
        touch("status/fastq_download.done")


############################################
localrules: fastq_all, generate_sample_table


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
        "Downloading FASTQ files using fastq-dl"
    resources:
        runtime=1440,
        mem_mb=32000
    params:
        accession=config["fastq-dl"]["accession"],
        threads=config["fastq-dl"]["threads"]
    shell:
        """
        mkdir -p {output}
        (date && fastq-dl -o {output.dir} -a {params.accession} --cpus {params.threads} --group-by-sample && touch {output.dummy} && date) &> {log}
        """

rule concat_fastq:
    input:
        manifest=config["manifest"]
    output:
        done="status/concat_fastq.done"
    params:
        fastq_dir=directory(os.path.join(RESULTS_DIR, "fastq")),
        output_dir=directory(os.path.join(RESULTS_DIR, "concatenated_fastq")),
        src=os.path.join(SRC_DIR, "parallel_concat_fastq.py")
    threads:
        config["fastq-dl"]["threads"]
    log:
        os.path.join(RESULTS_DIR, "logs/fastq/concat_fastq.log")
    message:
        "Concatenating FASTQ files"
    shell:
        "(date && "
        "python {params.src} -m {input.manifest} -f {params.fastq_dir} -o {params.output_dir} -t {threads} && "
        "touch {output.done} && "
        "date) &> {log}"

rule generate_sample_table:
    input:
        dummy=rules.concat_fastq.output.done,
        fastq_dir=rules.concat_fastq.params.output_dir
    output:
        sample_table=os.path.join(RESULTS_DIR, "sample.tsv")
    log:
        os.path.join(RESULTS_DIR, "logs/fastq/generate_sample_table.log")
    params:
        src=os.path.join(SRC_DIR, "generate_sample_table.sh")
    message:
        "Generating sample table from concatenated fastq files"
    shell:
        "(date && "
        "{params.src} {input.fastq_dir} {output.sample_table} && "
        "date) &> {log}"  
