# Human organogenesis atlas

Analysis code for the human organogenesis chromatin accessibility atlas (HOPA). The code follows Figures 1–8, from cell annotation and regulatory element discovery to comparative genomics and variant interpretation.

[Explore the atlas](https://sunkeyong.github.io/sun-lab-website/human-atlas.html#overview) · [Download data](https://sunkeyong.github.io/sun-lab-website/human-atlas.html#data) · [Find an original filename](docs/FILE_MAP.tsv)

## Analyses by figure

| Figure | Analysis | Contents |
| --- | --- | --- |
| [1](Figure_1/) | [Cell atlas](Figure_1/) | Raw read processing, sublibrary quality control, cell annotations and UMAP. |
| [2](Figure_2/) | [Candidate cis-regulatory elements](Figure_2/) | Peak calling, cell-type specificity, conservation scores and peak embeddings. |
| [3](Figure_3/) | [ChromBPNet](Figure_3/) | Training examples, quality metrics, model interpretation and motif analysis. |
| [4](Figure_4/) | [Regulatory evolution](Figure_4/) | Cross-species alignments, aligned fractions and comparisons across lineages. |
| [5](Figure_5/) | [Ape cCREs](Figure_5/) | Ape regulatory elements, motif matches and sequence interpretation. |
| [6](Figure_6/) | [Accelerated regions and conserved deletions](Figure_6/) | HAR, HAQER and hCONDEL comparisons, HAR variants and predicted effects. |
| [7](Figure_7/) | [Complex traits](Figure_7/) | Stratified LD score regression, credible sets and variant effect predictions. |
| [8](Figure_8/) | [Enhancer evolution](Figure_8/) | Candidate selection for validation and plots of sequence variation. |

[Figures 6 and 7](Figures_6_7_AAQ/) share the analysis of AAQ-weighted predictions for GWAS variants, human accelerated regions (HARs) and human-specific conserved deletions (hCONDELs).

## Working with the code

1. Open the relevant figure directory. Read its notes and any analysis-specific README before running a script.
2. Use the [data and methods page](https://sunkeyong.github.io/sun-lab-website/human-atlas.html#data) for atlas tables, hg38 reference annotations, conservation tracks and variant scores. Raw reads, trained models and some intermediate files require separate inputs.
3. Adjust the original laboratory paths, environment names and computing resources in your working copy. The collection includes R, Python, shell scripts and Jupyter notebooks. Requirements and workflow examples are kept with their analyses.

Match genomic intervals by coordinates and cell types by subtype ID. The peak calls and raw count matrix have different row counts and column orders. The [Figure 7 input snapshot](Figure_7/Fig.7C_CAUSALdb_to_ChromBPNet_495930/) and the published GWAS scores are separate data products.

The [file map](docs/FILE_MAP.tsv) records all 141 source files. Notebook outputs and execution counts have been cleared. The LDSC source is included once in extracted form. Original analysis paths remain in the scripts for reference.
