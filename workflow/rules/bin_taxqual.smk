"""
Author: Susheel Bhanu BUSI
Affiliation: Molecular Ecology group, UKCEH
Date: [2023-11-20]
Run: snakemake -s workflow/rules/bin_taxqual.smk --use-conda --cores 4 -rp
Latest modification:
Purpose: Taxonomy and quality of bins
"""


############################################
rule taxqual:
    input:
        os.path.join(RESULTS_DIR, "bins/gtdbtk_final"),
        os.path.join(RESULTS_DIR, "bins/checkm2/quality_report.tsv"),
        os.path.join(RESULTS_DIR, "bins/finalbins/finalbins_cov.txt")
    output:
        touch("status/bin_taxqual.done")


############################################
# localrules: 


############################################
# GTDBTK taxonomy
rule gtdbtk:
    input:
        rules.drep.output.final
    output:
        directory(os.path.join(RESULTS_DIR, "bins/gtdbtk_final"))
    log:
        os.path.join(RESULTS_DIR, "logs/gtdbtk.log")
    conda:
        os.path.join(ENV_DIR, "gtdbtk.yaml")
    params:
        config["gtdbtk"]["path"]
    threads:
        config["gtdbtk"]["threads"]
    message:
        "Running GTDB on MAGs"
    shell:
        "(date && "
        "export GTDBTK_DATA_PATH={params} && gtdbtk classify_wf --cpus {threads} -x fa --genome_dir {input} --out_dir {output} --skip_ani_screen && "
        "date) &> >(tee {log})"

# install checkm database
rule checkm_db:
    output:
        os.path.join(DB_DIR, "CheckM2_database/uniref100.KO.1.dmnd")
    log:
        os.path.join(RESULTS_DIR, "logs/checkm2_db.log")
    conda:
        "/hdd0/susbus/tools/conda_envs/checkm2"
#        os.path.join(ENV_DIR, "checkm2.yaml")
    message:
        "Downloading the checkm2 database"
    shell:
        "(date && checkm2 database --download --path $(dirname $(dirname {output})) && date) &> >(tee {log})"
   
# Checking bin quality
rule checkm_final:
    input:
        drep=rules.drep.output.final,
        db=rules.checkm_db.output[0]
    output:
        tsv=os.path.join(RESULTS_DIR, "bins/checkm2/quality_report.tsv")
    conda:
        "/hdd0/susbus/tools/conda_envs/checkm2"
#        os.path.join(ENV_DIR, "checkm2.yaml")
    log:
        os.path.join(RESULTS_DIR, "logs/checkm/checkm.out.log")
    threads:
        config["checkm"]["threads"]
    params:
        ext=config["checkm"]["extension"],
        db=os.path.join(DB_DIR, "CheckM2_database/uniref100.KO.1.dmnd"),
        checkm2=os.path.join(SUBMODULES, "checkm2/bin/checkm2")
    message:
        "Running Final Checkm on dereplicated output"
    shell:
        "(date && "
        "export CHECKM2DB={params.db} && "
        "checkm2 predict --threads {threads} -x {params.ext} --input {input.drep} --output-directory $(dirname {output.tsv}) --force && "
        "date) &> >(tee {log})"

# Generating coverage for all bins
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
        cont=rules.concatenate_mags.output,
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
        os.path.join(RESULTS_DIR, "bam/cat_mags.fa.{sid}_filtered.R1.fq.bam"))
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
        os.path.join(RESULTS_DIR, "bins/finalbins/cat_mags_cov.txt") 
    log:
        out=os.path.join(RESULTS_DIR, "logs/concat_cat_mag_coverage.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/concat_cat_mag_coverage.err.log")
    message:
        "Concatenating the coverage files"
    shell:
        "(date && perl {input.script} {input.files} {output} && date) 2> {log.err} > {log.out}"
