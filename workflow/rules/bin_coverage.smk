"""
Author: Susheel Bhanu BUSI
Affiliation: Molecular Ecology group, UKCEH
Date: [2023-11-20]
Run: snakemake -s workflow/rules/bin_coverage.smk --use-conda --cores 4 -rp
Latest modification:
Purpose: Getting coverage for all bins
"""


############################################
rule taxqual:
    input:
        os.path.join(RESULTS_DIR, "bins/finalbins/finalbins_cov.txt")
    output:
        touch("status/bin_coverage.done")


############################################
# localrules: 


############################################
# CONCATENATING MAGS
rule concatenate_mags:
    input:
        mags=os.path.join(RESULTS_DIR, "bins/finalbins")
    output:
        os.path.join(RESULTS_DIR, "concat/cat_mags.fa")
    message:
        "Concatenating all dereplicated MAGS"
    shell:
        "(date && cat {input}/*.fa > {output} && date)"


rule mags_mapping_all:
    input:
        read1=os.path.join(RESULTS_DIR, "preprocessed/reads/{sid}/{sid}_filtered.R1.fq"),
        read2=os.path.join(RESULTS_DIR, "preprocessed/reads/{sid}/{sid}_filtered.R2.fq"),
        cont=rules.concatenate_mags.output
        #idx=rules.mapping_index.output
    output:
        temp(os.path.join(RESULTS_DIR, "bam/cat_mags.fa.{sid}_filtered.R1.fq.bam"))
    threads:
        config["mapping"]["threads"]
    conda:
        os.path.join(ENV_DIR, "coverm.yaml")
    params:
        tmp=os.path.join(RESULTS_DIR, "tmpdir")
    log:
        out=os.path.join(RESULTS_DIR, "logs/mapping/cat_mags_{sid}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/mapping/cat_mags_{sid}.err.log")
    message:
        "Running coverm to produce sorted bams for: {wildcards.sid}"
    shell:
        "(date && "
        "TMPDIR={params.tmp} coverm make -r {input.cont} -t {threads} -o $(dirname {output}) --discard-unmapped -c {input.read1} {input.read2} && "
        "date) 2> {log.err} > {log.out}"

# COVERAGE
rule cat_mag_coverage:
    input:
        os.path.join(RESULTS_DIR, "bam/cat_mags.fa.{sid}_filtered.R1.fq.bam")
    output:
        final=os.path.join(RESULTS_DIR, "bins/finalbins/cat_mags_cov_{sid}.txt")
    conda:
        os.path.join(ENV_DIR, "coverm.yaml")        
    threads:
        config["mapping"]["threads"]
    priority: 
        50
    log:
        out=os.path.join(RESULTS_DIR, "logs/coverage/cat_mag_coverage_{sid}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/coverage/cat_mag_coverage_{sid}.err.log")
    message:
        "Estimating coverage for concatenated MAGs: {wildcards.sid}"
    shell:
        "(date && coverm contig -b {input} -m trimmed_mean -t {threads} -o {output.final} && date) 2> {log.err} > {log.out}"

rule concat_cat_mag_coverage:
    input:
        files = expand(os.path.join(RESULTS_DIR, "bins/finalbins/cat_mags_cov_{sid}.txt"), sid= SAMPLES.index),
        script=os.path.join(SRC_DIR, "mergeTables.pl")
    output:
        os.path.join(RESULTS_DIR, "bins/finalbins/finalbins_cov.txt") 
    log:
        out=os.path.join(RESULTS_DIR, "logs/concat_cat_mag_coverage.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/concat_cat_mag_coverage.err.log")
    message:
        "Concatenating the coverage files"
    shell:
        "(date && perl {input.script} {input.files} {output} && date) 2> {log.err} > {log.out}"
