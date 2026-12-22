# Frozen external evidence

The two source alleles and a lifted coordinate are insufficient to establish the reference allele at every locus. The archived review used registry placements and original GWAS evidence. This release preserves the decisions needed to reproduce the model input list offline.

## Data included in this repository

All three gzip tables use a one-based group identifier. It is the first data row of that group in the ordered hg38 table. The complete source-to-lift relationship must match the SHA-256 value in `evidence/manifest.json` before a row can be used.

| Table | What it preserves |
| --- | --- |
| `legacy.tsv.gz` | Earlier rank numbers and registry decision categories for 326,309 groups, plus support masks for indels from the pre-study audit |
| `registry.tsv.gz` | Historical hg19 and hg38 registry masks for 9,473 later indel groups, plus supplementary dbSNP support where available |
| `studies.tsv.gz` | Confirmed events aggregated by group, assembly, direction and proof category, with the number of supporting study rows |

The original annotation sources included Ensembl variation release 116, NCBI dbSNP and available original GWAS study data. In a support mask, `0` means the first allele of the group representative can be REF, `1` means the second, and `01` supports both possibilities. These codes are not genotypes. The value `.` denotes an unused field. The labels `absent`, `unusable`, `other_chr` and `no_match` retain different outcomes of the registry check.

The earlier review supplied 23,035 confirmed study records and the expanded review supplied 5,587. Multiple records can support one direction. In total, 7,278 earlier groups and 2,730 later groups gained at least one confirmed event from these studies. Eight earlier groups and one later group had both directions supported. Unconfirmed studies do not acquire a direction from another study.

The primary ID of an old group normally receives an event suffix if both directions are retained. One deletion retained a previously issued bare rank identifier when an insertion was confirmed later. This exception is stored in the manifest, separately from allele resolution.

## What is reproducible

From the original CAUSALdb table, references and accompanying evidence, the pipeline regenerates the five-field selection, coordinate conversion, grouping, comparison assignment, normalized edits, both sequence-window checks and final IDs. The public tables do not contain original association statistics, study access credentials, URLs, full variant rows or the final model inputs.

The original external review included source-specific data retrieval, checking study conventions and assessing agreement with published statistics. The pipeline consumes its frozen conclusions. It does not independently reconstruct the original web queries, authenticate to restricted studies, or recover per-study effect directions from the aggregate support table. This scope is deliberate so a later change in an external registry cannot silently change the published input set.

## Re-export by a maintainer

This optional step requires the four original evidence archives, whose SHA-256 values are listed under `archive_sha256` in the manifest. The ordinary reproduction uses the included tables and does not require these archives.

```bash
python freeze_evidence.py \
  --mapped results/mapped_rows.tsv \
  --legacy /archive/pre_study_review/variant_audit.tsv.gz \
  --registry /archive/snapshot_495930/new_indel_check.tsv \
  --early-studies /archive/early_review/indel_original_GWAS_evidence.tsv.gz \
  --later-studies /archive/snapshot_495930/additional_GWAS_evidence.tsv.gz \
  --out regenerated_evidence
```

The exporter uses pre-review registry masks for the earlier panel. For later indels it takes only the registry fields and checks the group identity. From study rows it accepts only `confirmed` entries with matching rsID, tested allele pair and length difference. It computes direction from the published REF and ALT lengths and retains the assembly. The older study identifiers are inspected only to preserve names assigned before the opposite direction was confirmed. No final score table is read.

For an independent validation against the archived model inputs and source map, run `python compare_snapshot.py results /archive/snapshot_495930`. This compares every row in both model files and each source row's scope and identifier sets. Ordering within a multi-ID source mapping has no meaning.
