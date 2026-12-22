# Methods and validation

## Analysis set

The 415 study identifiers in [the manifest](../config/studies.tsv) define the analysis set. Multiple GWAS versions can describe the same phenotype. The original inventory retained 318 standard analyses, 47 fixed-N approximations, 38 sensitivity analyses, seven version comparisons and five supplementary analyses. These labels describe provenance. All five categories enter the reported analysis and the BH procedure.

Conventional LDSC estimates genome-wide SNP heritability and its standard error. The screening statistic is their ratio, $Z_{h^2}=\widehat h^2/\mathrm{SE}(\widehat h^2)$. Screening informed the original curation. The workflow preserves the final manifest without imposing a new uniform threshold on $Z_{h^2}$.

## Peak annotations

[reference.py](../atlas_ldsc/reference.py) ranks finite `Evolutionary_distance` values across the entire autosomal atlas before subsetting by cell type. This score represents sequence conservation. Exact ties are ordered by the ascending pandas hash of the GRCh38 coordinate string, with `index=False`. The ordered peak indices are split with `numpy.array_split`. Increasing distance corresponds to increasing conservation in this atlas.

| Peak membership | Number of peaks |
| --- | ---: |
| All autosomal peaks | 986,885 |
| Low sequence conservation | 328,642 |
| Intermediate sequence conservation | 328,641 |
| High sequence conservation | 328,641 |
| Missing distance, included only in all peaks | 961 |

The SNP position is the BIM base-pair position minus one. A SNP belongs to an annotation if its position is inside any corresponding half-open interval. Overlapping intervals within one annotation contribute a single binary indicator. SNPs can belong to multiple annotations. The reference code uses a 1-cM LD window, a computational block size of 50, three-decimal LD scores and common-SNP counts at minor allele frequency above 5%.

## GWAS screening

[fit.py](../atlas_ldsc/fit.py) aligns finite Z scores with positive sample sizes to the reference by rsID. It retains the first valid record for duplicate IDs, allows allele swaps and strand complements and excludes ambiguous A/T and C/G SNPs. The matched association statistic is $Z_\mathrm{GWAS}^2$. The univariate screen uses the first baseline LD score, a free intercept, the two-step threshold of 30 and 200 jackknife blocks.

For the stratified fits, the harmonized input path keeps $\chi_j^2 < \max(80, 0.001\max_j N_j)$ and requires at least 600,000 retained SNPs across all 22 autosomes. Authorized aligned archives enter after this step. The reference SNP vector contains 1,186,879 entries in chromosome and position order, verified by SHA-256. Study-specific N conventions and original regression counts are recorded in the manifest.

## Stratified regression

Each regression tests one target annotation, defined by a cell subtype and a peak group. Its expected association statistic at SNP $j$ is modeled as

$$
E[\chi_j^2] = \alpha + N_j \left(
\tau_T \ell_{j,T} + \tau_B \ell_{j,B} +
\sum_{c=1}^{53} \tau_c \ell_{j,c}
\right).
$$

Here $\alpha$ is a free intercept, $\ell$ denotes an annotation LD score, $T$ is the target and $B$ is the background. The 53 baseline terms come from baseline v1.2.

| Model | All peaks | Each conservation tertile |
| --- | --- | --- |
| `atlas`, primary | Atlas union as background | Atlas union as background |
| `subtype`, sensitivity | Atlas union as background | All open peaks of the target subtype as background |

The atlas union includes the accessible peaks of all 131 subtypes. It is the same union in every primary fit. In the sensitivity model the subtype background accounts for the overall signal of that subtype. The tertiles enter separate regressions. Neither model provides a direct test of the difference between two tertiles.

[model.py](../atlas_ldsc/model.py) computes weighted least squares using the fixed aggregate-heritability weights of the LDSC cell-type procedure. It accumulates cross-products in 200 contiguous blocks of regression SNPs, fits the full model, and deletes each block in turn to obtain the jackknife standard error. Regression SNPs use HapMap3 weights excluding the MHC. The target coefficient $\tau_T$ estimates a conditional contribution to per-SNP heritability. Its magnitude depends on the annotation scale.

## Inference and display

[results.py](../atlas_ldsc/results.py) uses the coefficient statistic $Z_\tau=\widehat\tau_T/\mathrm{SE}(\widehat\tau_T)$ and the upper-tail test $P=\Phi(-Z_\tau)$. This statistic measures evidence for a positive conditional effect. A Z score alone does not give a fold enrichment.

For each of the four peak groups, BH adjustment uses all $415\times131=54{,}365$ one-sided tests. There are 217,460 rows in the supplementary table. Study ID, cell subtype ID and peak group form its primary key. Combining partial grids, adjusting a plot subset, and pooling all four groups into a single BH family would change the analysis.

The overview shows only studies with at least one all-peaks q ≤ 0.05. The display group is the major class with the largest fraction of significant subtypes. Ties favor the larger mean Z among significant subtypes. Studies significant in at least 42 subtypes have the display label “Broad”. This visual grouping has no role in inference. The selected heatmap and dot plots are descriptive displays, with the original order and labels stored in `config/`.

## Validation of this code release

The following checks were performed during preparation of the repository. Historical analysis files are required to repeat comparisons against the original run.

| Check | Observed result |
| --- | --- |
| Reassemble the original archived regression outputs and apply group-wise BH | All 217,460 rows matched the supplementary CSV. Maximum absolute differences in τ, SE, Z, P and q were zero at the recorded precision. |
| Refit GWAS-095, GWAS-230 and GWAS-234 for C6.2, C1.9 and C2.19 using archived inputs and both all-peak and tertile scores | 36 regressions. Maximum absolute differences were below 2.4 × 10⁻¹² for Z and 3.7 × 10⁻¹³ for P. |
| Reassign conservation groups using the original peak matrix | All 986,885 assignments and the peak counts for each of 131 subtypes matched the archive. |
| Recompute binary all-peak annotations on chromosome 22 | All 140,592 SNP rows across 131 cell subtypes matched. |
| Rebuild chromosome 22 LD scores from the peak matrix and reference genotypes | All 17,450 regression SNPs × 525 annotations matched at three-decimal precision. Baseline scores, common-SNP counts and regression weights matched exactly. |

The full-table comparison reuses archived estimates. The fresh regression comparison covers the 36 specified fits. A complete refit from independently acquired provider files would also depend on source version, upstream filtering and sample-size convention.

The synthetic PLINK test used Python 3.12 and bitarray 2.9.3. The chromosome 22 check ran on a separate Python 3.14 system with bitarray 3.12.5. A temporary copy of the LDSC reader converted its decode iterator to a list before NumPy conversion. That compatibility change is unnecessary with the pinned environment.
