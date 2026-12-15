# 16S rRNA Microbiome Analysis of the Mouse Gut

**CGSB Assignment – Track B**

## Project overview

This project investigates whether gut microbial community composition and diversity change with age in mice using 16S rRNA sequencing data.

Samples are divided into two groups:
- **Early:** days 0–9 after weaning
- **Late:** days 141–150 after weaning

The workflow uses DADA2 for sequence processing, SILVA for taxonomic assignment, phyloseq for diversity analysis, and Snakemake for workflow management. SLURM is used for cluster execution.

## Workflow

1. FastQC quality assessment of forward and reverse reads.
2. Filtering and trimming using DADA2.
3. Denoising, paired-read merging, ASV table construction, and chimera removal.
4. Taxonomic assignment using the SILVA reference database.
5. Alpha and beta diversity analysis and genus-level composition analysis.
6. MultiQC aggregation of FastQC reports.

## Analysis methods

- Observed ASV richness and Shannon diversity.
- Wilcoxon rank-sum test comparing Shannon diversity between age groups.
- Bray–Curtis dissimilarity and Principal Coordinates Analysis (PCoA).
- Genus-level relative abundance plots showing the top 10 genera.

Samples with fewer reads than the selected rarefaction depth are excluded.

## Parameter experiments

| Configuration | Rarefaction depth | Seed |
|---|---:|---:|
| Original | 1500 | 1 |
| Seed experiment | 1500 | 42 |
| Depth experiment | 3000 | 1 |
| Combined experiment | 3000 | 42 |

The rarefaction seed and depth were varied to examine their effects on the results. Denoising uses a separate fixed seed of 100.

## Repository contents

- `Snakefile` – Snakemake workflow.
- `run_snakemake.sbatch` – SLURM submission script.
- `config.example.yaml` – portable configuration template.
- `envs/` – Conda environments.
- `scripts/` – R analysis scripts.
- `figures/` – analysis plots and workflow diagrams.
- `tables/` – diversity and read-tracking tables.
- `REPORT.md` – parameter exploration report.
- `AI_USE.md` – AI usage disclosure.

## Running the workflow

Install Snakemake and Conda/Mamba, then configure the paths to the FASTQ files and SILVA reference database.

Create your local configuration:

```bash
cp config.example.yaml config.yaml
```

Edit `config.yaml` with the correct paths for your system.

For a dry run:

```bash
snakemake -n
```

For SLURM execution:

```bash
sbatch run_snakemake.sbatch
```

To use an alternative parameter file:

```bash
sbatch run_snakemake.sbatch my_params_seed.yaml
```

## Reproducibility

The workflow uses YAML configuration files, Conda environments, and explicit random seeds. Raw sequencing data, intermediate files, and machine-specific configuration files are excluded from the repository.

See `REPORT.md` for the parameter exploration results and interpretation.
