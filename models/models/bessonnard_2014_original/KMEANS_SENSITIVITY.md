# Exploratory k-means analysis of Bessonnard endpoint cells

Run `kmeans_sensitivity.jl` directly in Julia. It reads the existing 500 endpoint rows from `models/results/bessonnard_2014_original/classification_sensitivity/endpoints.csv`. It does not rerun or alter the biochemical simulation. Outputs are saved separately under `models/results/bessonnard_2014_original/kmeans_sensitivity/`.

## What the publication says

Figure 3A of Bessonnard et al. (2014) shows simulated fates, including a 25-cell example with 12 Epi, 11 PrE and two undifferentiated cells, but does not give an explicit numerical classifier for those simulated cells. Figure 3B–E concern *experimental* NANOG/GATA6 measurements; their caption associates four- or five-group k-means with those measurements. The Methods section says the authors used R and XLSTAT with the Hartigan–Wong algorithm. The model description and Supplementary Figure S3 identify three stable biochemical states: NANOG-high/GATA6-low Epi, GATA6-high/NANOG-low PrE, and coexpressing ICM. The paper does **not** establish that k-means classified the simulated cells in Figure 3A. The analysis here is therefore a sensitivity check, not a recovered author method.

## Method and reproducibility

The script pools the final NANOG and GATA6 concentrations from 20 embryos (25 cells each), without scaling either published concentration unit, and fits k-means at `k=3`, `4`, and `5`. It uses k-means++ initialization and Lloyd centroid updates, **not** Hartigan–Wong. Each `k` has 100 explicit seeds: `2017 + 1000k` through `2017 + 1000k + 99`. The selected solution has the lowest within-cluster sum of squares. Iteration stops when memberships stop changing or the maximum centroid-coordinate shift is at most `1e-10`, with a 500-iteration limit. All 300 fits converged, in at most 16 iterations.

Adjusted Rand index (ARI) compares each fit with the selected solution without relying on cluster numbering. At `k=3`, all 100 fits gave the same partition (ARI 1). At `k=4`, 39/100 gave the exact selected partition; the mean ARI was 0.9935 and the minimum 0.9893. At `k=5`, 43/100 gave the exact selected partition; mean ARI was 0.9842 and minimum 0.8958. Grouping exploratory clusters by centroid expression, 61/100 `k=4` fits differed from the selected fate mapping for at most one cell. At `k=5`, 50/100 differed for at most two cells; seven fits had centroids that did not meet the prespecified mapping rule and were left unmapped. The per-start results are in `initialization_stability.csv` and `mapped_initialization_stability.csv`.

## Centroids and fate interpretation

The `k=3` centroids are unambiguous in the three expected biochemical patterns:

| Fate | NANOG | GATA6 | Cells |
|---|---:|---:|---:|
| Epi | 1.839 | 0.018 | 234 |
| PrE | 0.051 | 2.072 | 194 |
| ICM | 1.214 | 1.278 | 72 |

At `k=4`, centroids `(1.843,0.005)` and `(0.045,2.076)` correspond to Epi and PrE. Two coexpressing centroids, `(1.519,0.896)` and `(1.057,1.449)`, divide the ICM expression region. At `k=5`, the Epi centroid is `(1.843,0.005)`, the PrE centroid `(0.041,2.079)`, and three coexpressing centroids are `(1.170,1.354)`, `(0.757,1.670)`, and `(1.538,0.865)`. These extra groups represent position along the coexpression/transition region, not separate published lineages.

For the exploratory fate-level comparison, centroid patterns are mapped **before examining proportions**: Epi if centroid NANOG > 1.5 and GATA6 < 0.5; PrE if GATA6 > 1.5 and NANOG < 0.5; ICM if both exceed 0.5. All selected `k=4` and `k=5` centroids meet these criteria and have exactly one Epi and one PrE cluster. `centroids.csv` retains each cluster separately; the grouping does not erase them. This mapping is an analysis convention, not a method attributed to Bessonnard et al.

## Fate and ERK results

Fate percentages are means across 20 embryos; the attached SDs in `method_summary.csv` are **between-embryo** SDs, rather than uncertainty calculated by treating 500 cells as independent embryos.

| Classifier | Epi % | PrE % | ICM % | Epi mean ERK | PrE mean ERK | ERK OVL |
|---|---:|---:|---:|---:|---:|---:|
| Published proportions | 42.0 | 46.4 | 11.6 | — | — | — |
| Absolute thresholds | 46.0 | 38.4 | 15.6 | 0.0409 | 0.6045 | 0 |
| Nearest attractor | 46.2 | 40.2 | 13.6 | 0.0415 | 0.5922 | 0 |
| Tenfold ratio | 45.6 | 37.8 | 16.6 | 0.0400 | 0.6079 | 0 |
| K-means, `k=3` | 46.8 | 38.8 | 14.4 | 0.0433 | 0.6018 | 0 |
| K-means, `k=4`, exploratory grouping | 45.8 | 38.4 | 15.8 | 0.0404 | 0.6045 | 0 |
| K-means, `k=5`, exploratory grouping | 45.8 | 38.0 | 16.2 | 0.0404 | 0.6070 | 0 |

For `k=3`, Epi ERK has `n=234`, median `0.0407`, SD `0.0275`, and range `0.0206–0.1830`. PrE has `n=194`, median `0.6134`, SD `0.0808`, and range `0.3395–0.7094`. The observed ranges are disjoint. The same is true for the other interpretable classifications. OVL is the intersection of 30 normalized ERK bins on `[0,1]`, consistent with existing analyses. Zero sampled OVL is not proof of zero overlap between the underlying distributions.

K-means changes six cell labels relative to the absolute-threshold baseline at `k=3`; 10 relative to nearest attractor and 11 relative to the tenfold rule. Exploratory `k=4` and `k=5` grouping changes one and three baseline labels respectively. `classification_changes.csv` lists embryo, seed, cell ID, old fate and new fate for every method pair; `classification_changes_summary.csv` gives the pairwise counts. `fates_by_embryo.csv` holds per-embryo counts and proportions. `cell_assignments.csv` includes all 500 original endpoints, cluster IDs and interpretable fate labels.

The `expression_k3.pdf`, `expression_k4.pdf`, and `expression_k5.pdf` figures show each point and centroid. `classification_comparison.pdf` compares proportions with the publication; `erkdists_k3.pdf` uses the same green Epi and magenta PrE histogram/KDE convention as the existing figures. Clustering does not resolve the lower PrE proportion of this implementation, and ERK separation is robust to these fate assignments in the observed cells.
