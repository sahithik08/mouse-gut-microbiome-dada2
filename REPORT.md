# Impact of Rarefaction Depth and Random Seed on Gut Microbiome Diversity Analysis

## 1. Introduction

Microbiome analysis helps us understand the composition and diversity of microbial communities present in different samples. The results of microbiome analysis can be influenced by sequencing depth and data-processing parameters.

Rarefaction is commonly used to standardize sequencing depth across samples. It randomly subsamples reads from each sample to a specified depth. However, the selected rarefaction depth and random seed can influence the resulting diversity estimates and microbial community profiles.

This project investigates the effect of rarefaction depth and random seed on the analysis of a mouse gut microbiome dataset. The analysis compares samples collected during Early (days 0–9) and Late (days 141–150) time points.

## 2. Objectives

- To analyse the gut microbiome using a DADA2-based workflow.
- To compare the effects of different rarefaction depths.
- To examine the influence of different random seeds on the results.
- To compare alpha diversity, beta diversity and genus-level composition across configurations.
- To evaluate whether Shannon diversity differs between Early and Late samples.

## 3. Methodology

The analysis was performed using a Snakemake workflow integrating DADA2 and R-based microbiome analysis.

The main workflow steps included:

1. Quality assessment of raw sequencing reads.
2. Filtering and trimming of sequencing reads.
3. Denoising and chimera removal using DADA2.
4. Taxonomic classification using the SILVA reference database.
5. Alpha and beta diversity analysis.
6. Genus-level relative abundance visualisation.

Four configurations were compared:

| Configuration | Rarefaction depth | Random seed |
|---|---:|---:|
| Original | 1500 | 1 |
| Seed variation | 1500 | 42 |
| Depth variation | 3000 | 1 |
| Combined variation | 3000 | 42 |

The random seed was set before rarefaction using `set.seed()` to support reproducibility.

Alpha diversity was assessed using Observed richness and the Shannon index. Beta diversity was examined using Bray-Curtis dissimilarity and Principal Coordinates Analysis (PCoA). Genus-level relative abundance plots were also generated.

A Wilcoxon rank-sum test was included in the diversity analysis to compare Shannon diversity between the Early and Late groups.

## 4. Results

### 4.1 Effect of rarefaction depth on sample retention

At a rarefaction depth of 1500, all 19 samples were retained.

At a depth of 3000, 17 samples were retained. Two samples, F3D142_S208 and F3D143_S209, were excluded because they had only 2521 and 2518 non-chimeric reads, respectively.

This shows that increasing the rarefaction depth reduced the number of samples available for downstream analysis.

### 4.2 Alpha diversity comparison

Mean Observed richness and Shannon diversity were compared across the four configurations using the same 17 samples for a consistent comparison.

| Configuration | Mean Observed richness | Mean Shannon diversity |
|---|---:|---:|
| Original (1500, seed 1) | 81.12 | 3.453 |
| Depth 1500, seed 42 | 82.12 | 3.447 |
| Depth 3000, seed 1 | 86.59 | 3.476 |
| Depth 3000, seed 42 | 87.06 | 3.481 |

The results show small differences in alpha diversity estimates across configurations. The 3000-read configurations produced slightly higher mean Observed richness and Shannon diversity than the 1500-read configurations.

Changing the random seed at the same rarefaction depth also produced small differences in the estimates.

### 4.3 Beta diversity comparison

Bray-Curtis dissimilarity was used to examine differences in microbial community composition. PCoA was used to visualise the resulting distance matrices.

The percentage of variation explained by the first two axes was:

| Configuration | Axis 1 | Axis 2 | Total |
|---|---:|---:|---:|
| Original (1500, seed 1) | 46.3% | 15.4% | 61.7% |
| Depth 1500, seed 42 | 45.5% | 16.0% | 61.5% |
| Depth 3000, seed 1 | 46.2% | 17.6% | 63.8% |
| Depth 3000, seed 42 | 46.9% | 17.1% | 64.0% |

The first two PCoA axes explained approximately 61.5% to 64.0% of the variation across the configurations.

These differences indicate that the parameter settings influenced the resulting PCoA representation. However, the explained variance percentages alone do not establish whether Early and Late samples form distinct clusters.

### 4.4 Genus-level composition

Genus-level relative abundance plots were generated for all four configurations.

Most of the displayed genus labels were similar across the configurations. These included Alistipes, Roseburia, Oscillibacter, Lactobacillus, Bacteroides, Ligilactobacillus and Lachnospiraceae NK4A136 group.

Some differences were observed in the displayed labels. For example, HT002 appeared in the depth 3000, seed 1 configuration, while Turicibacter appeared in the other configurations.

These differences suggest that rarefaction settings can influence which taxa are retained or displayed in the resulting profiles. However, the genus labels alone do not establish changes in relative abundance.

### 4.5 Statistical comparison of Shannon diversity

A Wilcoxon rank-sum test was used to compare Shannon diversity between the Early and Late groups.

The available diversity log reported:

- W statistic = 65
- p-value = 0.1128
- Significance threshold = 0.05

Since the p-value was greater than 0.05, the result was not statistically significant.

Therefore, the test did not provide sufficient evidence of a difference in Shannon diversity between the Early and Late groups.

This result should be interpreted in the context of the configuration that generated the inspected log. The available log excerpt did not establish which of the four configurations produced this particular test result, so the p-value should not be assumed to apply to all four configurations.

### 4.6 Additional observations during analysis

During rarefaction, 13 OTUs were removed because they were no longer present in any sample after random subsampling.

The pipeline also displayed a warning related to `aes_string()` being deprecated in ggplot2. This warning was associated with the phyloseq package and did not indicate a failure in the analysis.

## 5. Discussion

The analysis demonstrates that rarefaction depth and random seed can influence microbiome analysis results.

Increasing the rarefaction depth from 1500 to 3000 reads resulted in the exclusion of two samples with insufficient sequencing depth. The mean Observed richness and Shannon diversity were slightly higher in the 3000-read configurations when comparing the same 17 samples.

Changing the random seed also produced small variations in the diversity estimates. This highlights the influence of random subsampling on microbiome results.

The PCoA results showed slight differences in the variation explained by the first two axes. However, these values alone cannot confirm differences in community clustering between age groups.

The Wilcoxon test reported a p-value of 0.1128, which did not indicate a statistically significant difference in Shannon diversity between Early and Late samples for the run represented by the inspected log.

Overall, the results suggest that rarefaction settings can influence sample retention and diversity estimates. Therefore, selecting appropriate parameters and recording them clearly are important for reproducible microbiome analysis.

## 6. Limitations

- Only two rarefaction depths and two random seeds were examined.
- Increasing the rarefaction depth resulted in the exclusion of two samples.
- The Wilcoxon result reported in the available log could not yet be confidently assigned to one specific configuration.
- PCoA explained variance was compared, but the separation of Early and Late groups was not statistically evaluated.
- Genus-level plots were compared visually; individual changes in relative abundance were not statistically tested.

## 7. Conclusion

This project examined how rarefaction depth and random seed influence the analysis of mouse gut microbiome data.

The results showed that increasing rarefaction depth affected sample retention and produced small changes in alpha diversity estimates. Different random seeds also resulted in minor variations in the diversity measurements.

The findings highlight the importance of documenting rarefaction parameters and maintaining reproducibility in microbiome analysis. The use of a consistent workflow and comparison of multiple parameter settings provides a better understanding of how data-processing choices can influence the final results.
