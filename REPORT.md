# **Impact of Rarefaction Depth and Random Seed on Gut Microbiome Diversity Analysis**

## 1. Introduction

Microbiome analysis helps us understand the composition and diversity of microbial communities present in different samples. The results of microbiome analysis can be influenced by sequencing depth and data-processing parameters.

Rarefaction is commonly used to standardize sequencing depth across samples. It randomly subsamples reads from each sample to a specified depth, allowing diversity comparisons while reducing differences caused by sequencing effort. However, choosing a higher rarefaction depth can result in the exclusion of samples that do not have sufficient sequencing reads.

In this study, four microbiome pipeline configurations were compared to understand the effect of different rarefaction settings on alpha diversity, beta diversity, and genus-level composition.

## 2. Objectives

The main objectives of this analysis were:

1. To compare microbiome diversity results obtained using different rarefaction settings.
2. To examine the effect of rarefaction depth on sample retention.
3. To compare alpha diversity using Observed richness and Shannon diversity.
4. To compare beta diversity using Bray–Curtis dissimilarity and Principal Coordinates Analysis (PCoA).
5. To examine the consistency of genus-level microbial composition across the different runs.
6. To evaluate the effect of changing the random seed on reproducibility.

## 3. Methodology

The microbiome analysis was performed using a Snakemake-based workflow. The workflow included read filtering, denoising, chimera removal, taxonomic classification, and diversity analysis.

Four configurations were compared:

| Run                        | Rarefaction depth | Random seed |
| -------------------------- | ----------------: | ----------: |
| Original                   |              1500 |           1 |
| Run 1: Seed experiment     |              1500 |          42 |
| Run 2: Depth experiment    |              3000 |           1 |
| Run 3: Combined experiment |              3000 |          42 |

The original configuration was used as the baseline. The denoising script also used a separate fixed seed of 100 during error learning; this was not changed between configurations.

### 3.1 Read processing

The sequencing reads were processed through quality filtering and denoising. DADA2 was used to infer amplicon sequence variants (ASVs), followed by paired-read merging and chimera removal.

The read-tracking results were used to examine the number of reads retained at different processing stages.

### 3.2 Alpha diversity

Alpha diversity was evaluated using two measures:

- **Observed richness:** Represents the number of observed ASVs in a sample.
- **Shannon diversity:** Measures both the number of ASVs and how evenly reads are distributed among them.

Mean values were calculated using the same 17 samples across all four configurations to make the comparison consistent.

The workflow also performs a Wilcoxon rank-sum test to compare Shannon diversity between the Early and Late groups.

### 3.3 Beta diversity

Beta diversity was evaluated using Bray–Curtis dissimilarity. Principal Coordinates Analysis (PCoA) was used to visualize differences in microbial community composition between samples.

The percentages of variation explained by the first two axes were recorded.

### 3.4 Genus-level composition

Genus-level relative abundance barplots were generated to compare the taxonomic composition of samples across the different configurations. The ten most abundant genera were displayed, while the remaining genera were grouped as "Other".

## 4. Results

### 4.1 Sample retention

The number of samples retained differed depending on the rarefaction depth.

| Run                                 | Number of samples retained |
| ----------------------------------- | -------------------------: |
| Original (1500, seed 1)             |                         19 |
| Seed experiment (1500, seed 42)     |                         19 |
| Depth experiment (3000, seed 1)     |                         17 |
| Combined experiment (3000, seed 42) |                         17 |

The depth-3000 configurations retained 17 samples, whereas the depth-1500 configurations retained all 19 samples.

Two samples, F3D142_S208 and F3D143_S209, had only 2521 and 2518 non-chimeric reads, respectively. Since these values were below the selected rarefaction depth of 3000, the samples were excluded.

This demonstrates that increasing rarefaction depth can reduce the number of samples available for downstream diversity analysis.

### 4.2 Alpha diversity analysis

Alpha diversity was compared using mean Observed richness and mean Shannon diversity across the same 17 samples.

| Run                                 | Mean Observed richness | Mean Shannon diversity |
| ----------------------------------- | ---------------------: | ---------------------: |
| Original (1500, seed 1)             |                  81.12 |                  3.453 |
| Seed experiment (1500, seed 42)     |                  82.12 |                  3.447 |
| Depth experiment (3000, seed 1)     |                  86.59 |                  3.476 |
| Combined experiment (3000, seed 42) |                  87.06 |                  3.481 |

The combined configuration showed the highest mean observed richness (87.06), followed closely by the depth-3000, seed-1 configuration (86.59).

Shannon diversity values were relatively similar across all four configurations. The highest mean Shannon diversity was observed in the combined configuration (3.481), while the lowest was observed in the seed-42, depth-1500 configuration (3.447).

Changing the random seed at the same rarefaction depth produced relatively small differences in the mean diversity values. Increasing the rarefaction depth produced slightly higher mean richness and Shannon diversity among the common samples.

Overall, the alpha-diversity estimates were relatively stable across the tested configurations, although small differences were observed.

### 4.3 Beta diversity analysis

Bray–Curtis dissimilarity was used to compare microbial community composition between samples. The results were visualized using PCoA.

| Run                 | PCoA Axis 1 | PCoA Axis 2 | Total variation explained |
| ------------------- | ----------: | ----------: | ------------------------: |
| Original            |       46.3% |       15.4% |                     61.7% |
| Seed experiment     |       45.5% |       16.0% |                     61.5% |
| Depth experiment    |       46.2% |       17.6% |                     63.8% |
| Combined experiment |       46.9% |       17.1% |                     64.0% |

The first two PCoA axes explained between 61.5% and 64.0% of the total variation across the four configurations.

The combined configuration showed the highest explained variation (64.0%), while the seed experiment showed the lowest (61.5%).

These results indicate that the proportion of variation represented by the first two PCoA axes remained relatively consistent across the different settings. However, the percentages alone do not establish whether the sample clustering patterns were similar.

### 4.4 Genus-level composition

The genus-level relative abundance plots were compared to examine the consistency of taxonomic composition.

Most of the genus labels were shared across the configurations.

Commonly observed groups included:

- Alistipes
- Roseburia
- Oscillibacter
- Lactobacillus
- Bacteroides
- Ligilactobacillus
- Lachnoclostridium
- Lachnospiraceae NK4A136 group
- Unassigned
- Other

Turicibacter was listed in the original, seed-42, and combined configurations, but was not listed in the depth-3000, seed-1 configuration. HT002 appeared in the depth-3000, seed-1 configuration but was not listed in the other configurations.

These differences may be related to changes in the retained samples or relative abundance patterns. However, the extracted plot labels alone do not establish whether the abundance of a particular genus increased or decreased.

## 5. Discussion

The comparison of the four microbiome pipeline configurations showed that rarefaction settings influenced sample retention and produced small differences in diversity estimates.

The depth-1500 configurations retained all 19 samples, whereas the depth-3000 configurations retained only 17. This was expected because two samples did not have enough non-chimeric reads to meet the selected rarefaction depth.

Despite the difference in sample retention, the mean Shannon diversity values were relatively similar across all four configurations. This suggests that the overall diversity estimates were not substantially different under the tested settings.

The depth-3000 configurations showed slightly higher observed richness and Shannon diversity. However, these differences should be interpreted cautiously because rarefaction involves random subsampling, and the higher depth also resulted in the exclusion of two samples.

The seed experiments produced relatively small differences in the mean alpha-diversity values. This suggests that the overall summaries were fairly stable under the two tested random seeds.

The beta-diversity results were also broadly similar in terms of the percentage of variation explained by the first two PCoA axes. The genus-level plots showed considerable overlap in the listed taxonomic groups, with a few differences between configurations.

Overall, the results demonstrate that rarefaction depth and random seed can influence microbiome analysis outputs. Parameter selection should therefore consider both the number of samples retained and the consistency of downstream diversity results.

## 6. Conclusion

This study compared four microbiome analysis configurations using different rarefaction depths and random seeds.

The depth-3000 configurations showed slightly higher mean alpha-diversity values but retained two fewer samples than the depth-1500 configurations. Shannon diversity values and PCoA explained-variation percentages were relatively similar across all four runs.

The genus-level plots also showed broadly similar taxonomic labels, although some differences were observed.

The findings suggest that rarefaction settings can affect sample retention and diversity estimates. Selecting an appropriate rarefaction depth is therefore important for maintaining a balance between sequencing-depth standardization and the number of samples available for analysis.

## 7. Limitations

1. The mean alpha-diversity comparisons were descriptive and were calculated using the 17 samples common to all four configurations.
2. Although the workflow performs a Wilcoxon rank-sum test for Shannon diversity between Early and Late groups, its test statistic and p-value need to be considered separately when interpreting age-group differences.
3. The PCoA comparison was based on the percentage of variation explained by the first two axes. Actual sample clustering was not quantitatively assessed.
4. Genus-level comparisons were based on the taxonomic labels visible in the plots. Exact relative abundance values were not compared numerically.
5. The analysis involved only two rarefaction depths and two random seeds, so the conclusions are limited to the tested settings.

## 8. Overall Summary

The four pipeline configurations produced broadly comparable microbiome diversity patterns. The main difference was the reduction in sample retention at a rarefaction depth of 3000.

Although some variation was observed in alpha-diversity values, PCoA explained-variation percentages, and genus labels, the overall results were relatively consistent.

The comparison highlights the importance of selecting suitable rarefaction parameters when performing microbiome diversity analysis, while also considering sample retention and reproducibility.

