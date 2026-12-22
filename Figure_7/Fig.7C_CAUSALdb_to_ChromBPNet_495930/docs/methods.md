# Methods and reconciliation

## Selection and mapping

We selected rows in the CAUSALdb V2.1 credible-set table for which the SuSiE posterior inclusion probability (`susie`) was strictly greater than 0.05. The table included negative values such as −1.0, which failed this threshold. We deduplicated the ordered tuple `chr, bp, rsid, ea, nea` across studies, then sorted by numeric chromosome and position and lexicographically by rsID, EA and NEA. The order matters for matching archived evidence.

Each 1-based hg19 position was represented by the BED interval [bp − 1, bp) on the positive strand. We retained the source row number during UCSC liftOver with `-bedPlus=6 -tab`. On a reverse-strand mapping, we complemented each single-nucleotide allele without swapping the effect and non-effect labels. We set reverse-strand non-SNVs aside because mapping one base alone does not establish the corresponding left anchor.

## Comparison groups and allele resolution

A source group was defined by hg38 contig and position, rsID, an unordered pair of hg38 alleles, hg19 contig and position, and liftOver orientation. We preserved the first mapped row number as the group index. Alternative contigs remained in the mapping log and never entered the autosomal model inputs.

The earlier panel contributed historical identifiers and registry support for 326,309 groups. We retained its unresolved registry decisions. The expanded panel added 161,665 SNV groups and 9,473 indel groups. For new autosomal SNVs we checked both assemblies, including reverse complementation where applicable, and compared hg38 with the model FASTA.

For indels, we considered each tested allele as a candidate reference and checked it against each genome. We minimized and left-aligned edits. Identical local contexts with 64 flanking bases on each side permitted direct matching. Otherwise, we sought common unique 17-base anchors within flanks of 96, 384 and 1,536 bases, stopping at the first usable pair. Both tested haplotypes had to agree between the same anchors. We applied the archived registry evidence for the two assemblies and supplementary dbSNP evidence where available.

An indel can have both an insertion and a deletion at one rsID. For ambiguous groups we used only directions confirmed in the archived original-study review. Evidence could include published REF and ALT, documented marker conventions, or validated marker catalogues with study statistics. Frequency alone did not establish a direction. We kept distinct comparisons when different studies confirmed both events. We retained unresolved groups for review.

## Model representation

We removed common flanking sequence from the normalized alleles to produce 1-based scoring edits. An insertion is immediately before the reported base. A deletion starts at the reported base. We deduplicated by chromosome, edit position and the two scoring alleles. A prior rank took precedence over a new identifier for the same event.

For a zero-based edit start k we fetched reference sequence from k − 1,057 through k + 1,057, extending the right end by the positive amount of deleted sequence. Each model input consists of 1,057 upstream bases, its allele and the shared downstream sequence, truncated to 2,114 bases. We required two different sequences of exactly this length, A/C/G/T throughout, and allele 1 matching the model FASTA. For an empty allele we appended the first downstream base to **both** alleles without moving the edit. We regenerated both windows and required exact equality before and after padding. This convention preserves the model input. A standard left-anchored VCF position can differ by one base.

## Reconciliation

| Step | Change | Remaining | Unit |
| --- | ---: | ---: | --- |
| CAUSALdb V2.1 input | | 36,364,484 | study records |
| SuSiE PIP > 0.05 | | 2,577,402 | study records |
| Distinct ordered five-field tuples | | 631,521 | hg19 rows |
| Successfully lifted | −247 | 631,274 | mapped rows |
| Set reverse-strand non-SNVs aside | −30 | 631,244 | hg38 rows |
| Group swapped EA/NEA records | −133,797 | 497,447 | source groups |
| Set unresolved groups aside | −1,500 | 495,947 | source groups |
| Keep both directions where supported | +9 | 495,956 | candidate comparisons |
| Merge identical normalized edits | −4 | 495,952 | distinct comparisons |
| Exclude ambiguous sequence windows | −21 | 495,931 | comparisons |
| Exclude the ALT versus ALT comparison | −1 | **495,930** | model inputs |

The 1,500 unresolved groups represent 1,602 mapped rows. Subtracting 1,602 again would count the same exclusions twice. The 15 alternate-contig rows are also included in the unresolved records. The strict total equals 470,192 SNVs plus 12,123 insertions plus 13,615 deletions.

## Validation

The maintained release was rerun from the raw CAUSALdb table using only the references, chain, liftOver and frozen annotations. Both exported model TSVs matched the archived files byte for byte. The assignment scope and sets of comparison identifiers also matched for every mapped source record. The archived files were used only for the independent comparison.

The paired-window convention follows the historical variant-scorer snapshot `0e1e34199e63112aa618748bb79a206fc491300a`. No prediction, peak intersection, trait enrichment or downstream effect-size selection is performed here.
