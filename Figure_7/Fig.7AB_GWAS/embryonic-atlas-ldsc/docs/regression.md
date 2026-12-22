# Running the regression workflow

Run these commands from the repository root after the [base installation](../README.md#quick-start). Use distinct directories for different inputs. The command line defaults to the primary `atlas` model.

## Install the LDSC dependency

The reference and univariate screening steps import the Python modules in [CBIIT/ldsc](https://github.com/CBIIT/ldsc/tree/6c673952cee74bd5c57aef1555a03b1c015399a0). Keep the checkout outside the tracked source tree. Use the pinned bitarray 2.9.3 with Python 3.12. The LDSC PLINK reader expects the decoding behavior of bitarray 2.x.

```bash
mkdir -p external data work
git clone https://github.com/CBIIT/ldsc.git external/ldsc
git -C external/ldsc checkout --detach 6c673952cee74bd5c57aef1555a03b1c015399a0
export PYTHONPATH="$PWD/external/ldsc"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest discover -s tests -v
```

The six tests include an end-to-end example with synthetic PLINK genotypes and a numerical comparison to `ldscore.regressions.Hsq`. The full analysis is intended for a high-memory machine. The 1,186,879 × 524 target LD score array alone occupies about 4.6 GiB in double precision. Intermediate matrices and baseline annotations increase peak memory use.

## Prepare the inputs

### Atlas

Use a GRCh38 peak set shared across all 131 subtypes. Names and IDs are defined in [subtype.color.txt](../config/subtype.color.txt).

| Input | Required columns |
| --- | --- |
| `data/HE_peaks_by_celltypes.csv` | Unique `Peaks` keys such as `chr1:9918-10419` and 131 Boolean columns named by subtype ID, such as `C1.1`. Use `True` and `False` or 1 and 0. |
| `data/HE_Peak_anno_meta.csv` | The first column is the same unique peak key. Additional columns are `chr`, `start`, `end` and numeric `Evolutionary_distance`. |

Coordinates are zero-based, half-open intervals. The chromosome field includes the `chr` prefix. The program retains chromosomes 1–22 and requires at least one positive subtype call per retained peak. A peak missing from the metadata or lacking a finite distance contributes only to the all-peaks model.

### Reference data

Obtain the European GRCh38 reference files associated with the [Gazal Lab release](https://zenodo.org/records/10515792). Use the PLINK reference panel, baseline v1.2 and HapMap3 weights excluding the MHC. The [reference checksums](../config/references.sha256) apply to the three individual archives. The enclosing GRCh38 archive has a different digest.

Place the three archives under `data/references/`. For archives with the original internal directory names, run the following on Linux.

```bash
(
  set -e
  cd data/references
  sha256sum -c ../../config/references.sha256
  for name in plink_files baseline_v1.2 weights
  do
    mkdir -p "$name"
    tar -xzf "$name.tgz" -C "$name"
  done
)
```

On macOS use `shasum -a 256 -c ../../config/references.sha256`. Check the extracted paths before running. The first chromosome should have this layout.

```text
data/references/
  plink_files/plink_files/1000G.EUR.hg38.1.bed
  plink_files/plink_files/1000G.EUR.hg38.1.bim
  plink_files/plink_files/1000G.EUR.hg38.1.fam
  baseline_v1.2/baseline_v1.2/baseline.1.l2.ldscore.gz
  baseline_v1.2/baseline_v1.2/baseline.1.l2.M_5_50
  weights/weights/weights.hm3_noMHC.1.l2.ldscore.gz
```

### GWAS summary statistics

Use the [study manifest](../config/studies.tsv) to identify the release and sample-size convention for each dataset. `supplement_id` names the file and `study_id` is the original identifier. `source_url` may point to a data portal or publication. Access terms vary. Obtain each source from its provider and complete provider-specific QC and conversion before using the code. Review ancestry and the suitability of the EUR LD reference for each study. Some cohort descriptions are incomplete.

Provide one whitespace-delimited gzip file per study, such as `data/sumstats/GWAS-095.sumstats.gz`. The following records are synthetic.

```text
SNP A1 A2 Z N
rs101 A G 1.27 98542
rs102 T C -0.48 97990
```

Use rsIDs for `SNP`, the two SNP alleles for `A1` and `A2`, a signed association statistic for `Z` and a positive analysis sample size for `N`. The regression uses Z². Preserve per-SNP N where specified. Some studies use effective sample sizes or a study-level approximation. See `n_basis` and the observed N range in the manifest.

## Build the LD scores

```bash
python -m atlas_ldsc reference \
  --matrix data/HE_peaks_by_celltypes.csv \
  --annotation data/HE_Peak_anno_meta.csv \
  --refs data/references \
  --out work/scores
```

This writes `peak_membership.tsv.gz`, `subtype_peak_counts.tsv` and `chr1.npz` through `chr22.npz`. Use `--chromosomes 22` for a first chromosome test. Regression requires all 22 files.

## Screen and fit

Run a single study first. The screening command records heritability, standard error, heritability Z, intercept, SNP count and sample-size range.

```bash
python -m atlas_ldsc fit --scores work/scores --sumstats data/sumstats \
  --studies GWAS-095 --screen-only --out work/check

python -m atlas_ldsc fit --scores work/scores --sumstats data/sumstats \
  --studies GWAS-095 --cells C6.2 --out work/check
```

The second command fits four regressions. Cell subsets go to `subsets/<selection-hash>/` so that a partial grid cannot replace a complete study. The full analysis can be split across processes using disjoint lists of `--studies` with the same output root. Each process loads the reference arrays.

```bash
python -m atlas_ldsc fit --scores work/scores --sumstats data/sumstats \
  --check-counts --out work/fits

python -m atlas_ldsc report --fits work/fits --out results/refit --figures
```

`--check-counts` enforces the number of retained SNPs in the original manifest. Matching counts alone do not establish identical inputs. If the source versions differ, review the differences before attempting to reproduce the figures. The report requires all 415 studies and checks the manuscript selection for the overview heatmap. Omit `--figures` for a complete reanalysis with changed display selections.

The default fit writes `work/fits/qc/GWAS-###.csv` and `work/fits/atlas/GWAS-###.csv`. The report assembles the 13-column supplementary table, computes BH q values and writes the summaries described in the [README](../README.md#results-and-figures).

For the alternate background model, supply `--model subtype` to both `fit` and `report`. Run the report without `--figures` and choose a separate output directory. See [model definitions](methods.md#stratified-regression).

## Reuse authorized intermediate files

For a direct rerun from the original caches, the expected layout is

```text
data/aligned/GWAS-095.npz
data/archived-scores/background.npz
data/archived-scores/all/cell.1.npz
data/archived-scores/bins/cell.1.npz
```

Repeat the LD score files for chromosomes 1–22. Repeat the aligned files for the desired studies. Each aligned archive contains zero-based indices `ix` into the ordered SNP vector, sample sizes `n` and association chi-square statistics `chi` after filtering. The program verifies the SHA-256 digest of each aligned archive and the reference SNP order. `input_sha256` refers to the exact aligned archive, while `source_sha256` refers to the source file recorded in the inventory.

```bash
python -m atlas_ldsc fit --archived-scores data/archived-scores \
  --aligned data/aligned --studies GWAS-095 GWAS-230 GWAS-234 \
  --cells C6.2 C1.9 C2.19 --check-counts --out work/replication
```

Aligned files have already passed QC, so they cannot be used to reconstruct the pre-filter heritability screen. To rerun all studies, omit both selectors. To use freshly rebuilt LD scores with aligned inputs, substitute `--scores work/scores` for `--archived-scores data/archived-scores`.
