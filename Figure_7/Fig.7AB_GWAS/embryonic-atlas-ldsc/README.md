# Stratified LD score regression in the human embryonic chromatin atlas

This repository tests whether common-variant heritability is enriched in accessible chromatin from **131 embryonic cell subtypes**. It covers **415 GWAS datasets**, representing 372 phenotype groups in 21 research domains. The primary model uses the union of accessible peaks across the atlas as a background annotation.

| Goal | Required input | Guide |
| --- | --- | --- |
| Check the reported statistics and regenerate the main figures | One supplementary CSV | [Quick start](#quick-start) |
| Rebuild LD scores, screen GWAS and run S-LDSC | Peak matrix, peak annotations, reference panel and harmonized GWAS | [Regression workflow](docs/regression.md) |
| Inspect study versions, sample sizes and data sources | Included metadata | [Study manifest](config/studies.tsv) |
| Review the statistical model and validation | No additional files | [Methods and validation](docs/methods.md) |

## Quick start

Use Python 3.12 and run the following commands from the repository root. The analysis works without a graphical display.

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

Four tests run with the base environment. Two additional tests run when the [pinned LDSC dependency](docs/regression.md#install-the-ldsc-dependency) is available. The tests use synthetic data.

Save the **unmodified** `Supplementary_Table_S_LDSC_by_Peak_Conservation.csv` from the study supplement under `data/`. No individual-level genotypes, GWAS summary statistics or LD scores are required for this step.

```bash
python -m atlas_ldsc report \
  --table data/Supplementary_Table_S_LDSC_by_Peak_Conservation.csv \
  --out results --figures
```

The command checks the study and subtype labels, verifies a complete grid of 217,460 unique rows, recomputes coefficient Z scores and one-sided P values for comparison, and verifies the Benjamini–Hochberg (BH) adjustment. The plots use the supplied values after validation. Each peak group has its own **54,365 tests**. Filtering a figure has no effect on the multiple-testing correction.

The following counts refer to GWAS–subtype pairs.

| Peak group | Tests | q < 0.05 | q < 0.01 |
| --- | ---: | ---: | ---: |
| All peaks | 54,365 | 5,787 | 3,884 |
| Low sequence conservation | 54,365 | 31 | 17 |
| Intermediate sequence conservation | 54,365 | 277 | 105 |
| High sequence conservation | 54,365 | 13,711 | 7,877 |

## Results and figures

`results/` contains `Significant_pairs.csv`, three distribution tables and a wide table of four Z scores per GWAS–subtype pair. The optional `--figures` flag writes PDF, SVG and plot data to `results/figures/`. The drawing code uses Arial, Liberation Sans or the bundled DejaVu Sans, in that order.

| File stem | Display |
| --- | --- |
| `overview` | All-peak q values for 361 studies with at least one subtype at q ≤ 0.05. The other 54 studies remain in the analysis. |
| `dotplots` | Eight selected studies, each with 131 subtypes in atlas order. The vertical axis shows −log₁₀ of the one-sided P value. Larger circles indicate q < 0.01. |
| `dotplots_individual.pdf` | Eight separate 38 × 25 mm plotting areas without the surrounding labels. |
| `conservation` | Coefficient Z scores for 22 studies, 11 subtypes and four peak groups. The matrix measures 74 × 40 mm. Frames mark designated subtypes. Dots and stars show q-value thresholds. |
| `density` | Gaussian kernel densities of all 54,365 Z scores per group. The common bandwidth is 0.20. The visible range is −6 to 6. |

The [figure configuration](config/panels.json) fixes the study selections, display order and short labels. The [tree coordinates](config/conservation_tree.tsv) preserve the manuscript dendrogram. The code does not recluster the displayed subset. The [subtype table](config/subtype.color.txt) provides subtype names, order and class colors.

## Scope and data access

The [regression workflow](docs/regression.md) starts with harmonized study-level files and atlas peak calls. It includes SNP alignment, conventional LDSC screening, annotation LD scores, stratified regression and reporting. Study-specific acquisition, upstream QC and conversion from heterogeneous source formats must be completed separately. Some providers require registration or agreement to access terms.

The repository contains code, tests and metadata. The supplementary CSV, atlas peak files, GWAS statistics, reference genotypes and intermediate arrays are distributed separately or require authorized access. The SHA-256 digest of the CSV used for validation is `133c6709b6cc0d10b7039f9bf8d1780317ce5151f0920d1a931b1feeb8e3c5be`. File hashes can change with line endings or spreadsheet re-export.

## References

The regression methods follow [Bulik-Sullivan et al. (2015)](https://doi.org/10.1038/ng.3211), [Finucane et al. (2015)](https://doi.org/10.1038/ng.3404) and the cell-type analysis described by [Finucane et al. (2018)](https://doi.org/10.1038/s41588-018-0081-4). The reference and screening steps import [CBIIT/ldsc](https://github.com/CBIIT/ldsc) as an external dependency. Source-specific citations and access links are recorded in the [study manifest](config/studies.tsv).

Related chromatin atlas and conservation analyses include [Zhang et al. (2021)](https://doi.org/10.1016/j.cell.2021.10.024), [Li et al. (2023)](https://doi.org/10.1126/science.adf7044) and [Zemke et al. (2023)](https://doi.org/10.1038/s41586-023-06819-6). This repository implements the models and peak definitions documented for the embryonic atlas.
