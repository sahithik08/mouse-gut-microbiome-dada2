# =============================================================================
# CGSB Assignment - Track B: 16S rRNA microbiome of the mouse gut (DADA2)
#   Question: does community composition and diversity change with age
#             (Early: days 0-9 vs Late: days 141-150 after weaning)?
#
# How to run (from this folder; see run_snakemake.sbatch):
#   snakemake -n                                    # dry run: list jobs, run nothing
#   sbatch run_snakemake.sbatch                     # full run with default parameters
#   sbatch run_snakemake.sbatch my_params.yaml      # defaults + your changes
#
# How Snakemake reads this file:
#   - Each `rule` is one step: it turns `input` files into `output` files.
#   - Snakemake starts from the files listed in `rule all` and works backwards,
#     finding the rule that makes each missing file, until it reaches the raw data.
#   - `{sample}` and `{read}` are wildcards: one rule, run once per value.
# =============================================================================

# ---- Settings ---------------------------------------------------------------
# All paths and default parameters live in config.yaml; nothing is hard-coded here.
# Values in my_params.yaml (if given on the command line) override these defaults.
configfile: "config.yaml"

RAW = config["reads_dir"].rstrip("/")          # folder holding the raw FASTQ files

# Find the samples from the file names, e.g. F3D0_S188_L001_R1_001.fastq -> F3D0_S188.
# glob_wildcards returns every value of {sample} that matches an existing file.
ALL, = glob_wildcards(RAW + "/{sample}_L001_R1_001.fastq")
# The "Mock" sample is an artificial control community, not a mouse: leave it out.
SAMPLES = sorted(s for s in ALL if not s.startswith("Mock"))


# ---- Target: the final files we want ----------------------------------------
# Snakemake builds whatever is needed to create these files.
rule all:
    input:
        "results/diversity/alpha.tsv",           # richness and Shannon per sample
        "results/diversity/alpha.pdf",           # alpha diversity, Early vs Late
        "results/diversity/bray_pcoa.pdf",       # beta diversity (Bray-Curtis PCoA)
        "results/diversity/genus_barplot.pdf",   # composition, top 10 genera
        # TODO (Task 2): write a MultiQC rule at the end of this file, then
        # remove the # from the next line so Snakemake builds the report.
        "results/multiqc/multiqc_report.html",


# ---- Read quality reports with FastQC (one job per read file) ---------------
# Not needed for the main result; these reports are the input for MultiQC (Task 2).
# {read} is R1 or R2, so this rule runs twice per sample.
rule fastqc:
    input: RAW + "/{sample}_L001_{read}_001.fastq"
    output: "results/fastqc/{sample}_L001_{read}_001_fastqc.zip"
    log: "logs/fastqc/{sample}_{read}.log"
    conda: "envs/qc.yaml"
    shell: "fastqc --outdir results/fastqc {input} &> {log}"


# ---- Step 1: filter and trim reads (one job per sample) ---------------------
# TODO 
# ---- Step 1: filter and trim reads (one job per sample) ---------------------
rule filter_trim:
    input:
        r1=RAW + "/{sample}_L001_R1_001.fastq",
        r2=RAW + "/{sample}_L001_R2_001.fastq"
    output:
        r1="results/filtered/{sample}_R1.fastq.gz",
        r2="results/filtered/{sample}_R2.fastq.gz",
        stats="results/filtered/{sample}.stats.tsv"
    params:
        trunc_f=config["dada2"]["trunc_f"],
        trunc_r=config["dada2"]["trunc_r"],
        maxee_f=config["dada2"]["maxee_f"],
        maxee_r=config["dada2"]["maxee_r"]
    threads: 2
    log: "logs/filter/{sample}.log"
    conda: "envs/dada2.yaml"
    script: "scripts/filter_trim.R"
#  Write `rule filter_trim`. Skill: a per-sample rule with a
#   wildcard and parameters taken from the config.
#   input : the R1 and R2 raw FASTQ for {sample}, in RAW
#           (file names look like {sample}_L001_R1_001.fastq)
#   output: results/filtered/{sample}_R1.fastq.gz
#           results/filtered/{sample}_R2.fastq.gz
#           results/filtered/{sample}.stats.tsv
#   params: trunc_f, trunc_r, maxee_f, maxee_r from config["dada2"]
#   threads: 2 | log: logs/filter/{sample}.log | conda: envs/dada2.yaml
#   script: scripts/filter_trim.R
#   Read the script first: it uses names like snakemake@input$r1.
#   Your input, output and params must use exactly those names.


# ---- Step 2: denoise, merge pairs, remove chimeras (one job, all samples) ---
# TODO 
# ---- Step 2: denoise, merge pairs, remove chimeras --------------------------
rule denoise:
    input:
        r1=expand("results/filtered/{sample}_R1.fastq.gz",
                  sample=SAMPLES),
        r2=expand("results/filtered/{sample}_R2.fastq.gz",
                  sample=SAMPLES)
    output:
        seqtab="results/dada2/seqtab_nochim.rds",
        track="results/dada2/read_tracking.tsv"
    threads: 8
    log: "logs/denoise.log"
    conda: "envs/dada2.yaml"
    script: "scripts/denoise.R"
#  Write `rule denoise`. Skill: an aggregating rule that waits for
#   ALL samples (hint: expand over SAMPLES).
#   input : the filtered R1 files of every sample, and the filtered R2 files
#   output: results/dada2/seqtab_nochim.rds, results/dada2/read_tracking.tsv
#   threads: 8 | log: logs/denoise.log | conda: envs/dada2.yaml
#   script: scripts/denoise.R  (check the names it expects)


# ---- Step 3: assign taxonomy (runs once) ------------------------------------
# Compares each ASV with the SILVA reference to name it (kingdom -> genus).
rule taxonomy:
    input:
        seqtab="results/dada2/seqtab_nochim.rds",
        ref=config["silva_train_set"],
    output: "results/dada2/taxa.rds"                # taxonomy per ASV (R object)
    threads: 8
    log: "logs/taxonomy.log"
    conda: "envs/dada2.yaml"
    script: "scripts/taxonomy.R"


# ---- Step 4: diversity and composition (runs once) --------------------------
# TODO 
# ---- Step 4: diversity and composition --------------------------------------
rule diversity:
    input:
        seqtab="results/dada2/seqtab_nochim.rds",
        taxa="results/dada2/taxa.rds"
    output:
        alpha="results/diversity/alpha.tsv",
        alpha_pdf="results/diversity/alpha.pdf",
        pcoa="results/diversity/bray_pcoa.pdf",
        genus="results/diversity/genus_barplot.pdf"
    params:
        depth=config["diversity"]["rarefy_depth"],
        seed=config["diversity"]["seed"]
    log: "logs/diversity.log"
    conda: "envs/dada2.yaml"
    script: "scripts/diversity.R"
#  Write `rule diversity`. Skill: a rule that calls an R script
#   with named inputs, outputs and params.
#   input : the chimera-free sequence table and the taxonomy table
#   output: results/diversity/alpha.tsv, alpha.pdf, bray_pcoa.pdf, genus_barplot.pdf
#   params: rarefy_depth and seed from config["diversity"]
#   log: logs/diversity.log | conda: envs/dada2.yaml
#   script: scripts/diversity.R  (check the names it expects)

# ---- QC summary: MultiQC (Task 2) -------------------------------------------
# TODO 
# ---- QC summary: MultiQC ----------------------------------------------------
rule multiqc:
    input:
        expand(
            "results/fastqc/{sample}_L001_{read}_001_fastqc.zip",
            sample=SAMPLES,
            read=["R1", "R2"]
        )
    output:
        "results/multiqc/multiqc_report.html"
    log: "logs/multiqc.log"
    conda: "envs/qc.yaml"
    shell:
        "multiqc results/fastqc "
        "--outdir results/multiqc "
        "--filename multiqc_report.html "
        "&> {log}"
#  Write `rule multiqc`: collect the FastQC reports of all samples
#   (R1 and R2) into results/multiqc/multiqc_report.html.
#   log: logs/multiqc.log | conda: envs/qc.yaml (MultiQC is already in it)
#   Think about the input: asking for the FastQC .zip files is what makes the
#   fastqc rule run.
