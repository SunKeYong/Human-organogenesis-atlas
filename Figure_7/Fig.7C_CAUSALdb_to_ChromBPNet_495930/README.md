# CAUSALdb V2.1 to ChromBPNet

This repository reproduces the **495,930 human allele comparisons** prepared for ChromBPNet from CAUSALdb V2.1. It starts from the original credible-set table and ends with a headerless, five-column hg38 file. It does not run a prediction model.

This is the snapshot **before** the subsequent review of 1,602 mapped records. The analysis used SuSiE PIP strictly greater than 0.05 across studies. It applied no minimum variant count per study, cumulative PIP threshold, peak overlap requirement or evolutionary filter.

[中文说明](README.zh-CN.md) · [Methods and counts](docs/methods.md) · [Evidence and provenance](docs/evidence.md) · [Input fingerprints](docs/inputs.md)

## Requirements

Use a Unix-like environment with Python 3.11 or newer and UCSC liftOver. The full validation run used Python 3.14.10, Biopython 1.88 and pysam 0.24.1. Python requirements are pinned in `requirements.txt`. No network connection or authentication is needed during reproduction once the prerequisites are available.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

## Inputs

| Input | Expected contents |
| --- | --- |
| `credible_set.txt` | CAUSALdb V2.1, release 20240623, original tab-delimited table, plain or gzip |
| `hg19ToHg38.over.chain.gz` | UCSC hg19 to hg38 mapping chain |
| hg19 and hg38 assembly references | UCSC sequences used to compare candidate haplotypes, in 2bit or indexed FASTA format |
| Model FASTA and index | The GRCh38 reference used for the 2,114-bp scoring windows, with chromosome names such as `chr1` |
| `evidence/` | Frozen, row-indexed annotation and study evidence included in this release |

Supply the database, UCSC executable, chain and reference genomes separately. See [input fingerprints](docs/inputs.md) for the exact build and file identities. Keep the three compressed evidence tables and their manifest in the repository. The pipeline checks the mapped rows before using the evidence.

## Run from the repository root

Set the five input paths below and put `liftOver` on your PATH. Alternatively add `--lift-over /path/to/liftOver`. By default, the FASTA index is read from `<fasta>.fai`. Pass `--fai` for a separate model index.

```bash
python run_pipeline.py \
  --credible-set /data/causaldb/credible_set.txt \
  --chain /data/chains/hg19ToHg38.over.chain.gz \
  --hg19 /data/refs/hg19.2bit \
  --hg38 /data/refs/hg38.2bit \
  --fasta /data/refs/model.hg38.fa \
  --out results
```

Use a new output directory for each run. The pipeline checks counts and SHA-256 fingerprints against [expected.json](expected.json) before making the output directory available. The historical output files are not required to run the pipeline.

## Which file goes to the model?

Use **`results/causaldb_PIP005.hg38.no_dash.tsv`**. Each line contains `chrom`, `pos`, `allele1`, `allele2` and `variant_id`, separated by tabs with no header. The position is 1-based, allele 1 matches the model FASTA, and both alleles contain only A, C, G or T. The file contains 470,192 substitutions, 12,123 insertions and 13,615 deletions.

The SHA-256 of this file is `75d1c219e0508f4c9064e22200c48840c70af011228c82f9ee2ca90955a53394`.

| Additional output | Purpose |
| --- | --- |
| `causaldb_PIP005.hg19.txt` and `causaldb_PIP005.hg38.txt` | Ordered five-field source tables |
| `causaldb_PIP005.hg19.unmapped.txt` and `causaldb_PIP005.hg38.reverse_review.tsv` | Unmapped loci and reverse-strand non-SNVs |
| `mapped_rows.tsv` | Coordinates and orientation in both assemblies with source indices |
| `source_to_model.tsv.gz` | Each mapped row, its group, assignment scope and eligible IDs |
| `causaldb_PIP005.hg38.chrombpnet.tsv` | Intermediate 495,952-row representation in which a dash denotes an empty allele |
| `strict_excluded.tsv` | The 22 exclusions with reasons |
| `QC.json` | Counts, file digests and runtime versions |

For `study_specific` rows, the listed IDs represent the union of comparisons supported by at least one study in that group. Do not assign these IDs to every study sharing the locus or interpret allele 2 as the GWAS effect allele. Study-level effect direction is outside this input-building workflow.

## Code map

- `run_pipeline.py` coordinates the run and enforces the archived checks.
- `selection.py` filters the original table and tracks each liftOver record.
- `records.py` defines the group key and input readers.
- `alleles.py` normalizes edits, matches haplotypes and validates paired sequences.
- `assemble.py` combines independent evidence with reference checks and exports both tables.
- `freeze_evidence.py` rebuilds the small evidence files from the original review archives when those archives are available.
- `compare_snapshot.py` optionally compares a reproduction with the original archive, including all 631,244 row assignments.

This repository replays the original external curation through versioned evidence. Re-querying current databases or repeating the original study-by-study review would constitute a separate analysis. Do not reuse this row-indexed evidence with a different PIP threshold or database release.
