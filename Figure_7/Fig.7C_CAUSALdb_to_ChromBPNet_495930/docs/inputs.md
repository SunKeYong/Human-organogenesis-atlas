# Reference inputs

The digests identify the files used in the archived full run. Equivalent packaging can change a file checksum. The pipeline verifies the ordered intermediate rows, final output checksums and counts independently. It does not use a reference file name as evidence of sequence identity.

| Resource | Archived source or preparation | SHA-256 |
| --- | --- | --- |
| CAUSALdb V2.1 | `credible_set.v2.1.20240623.tar.gz`, uncompressed `v2.1/credible_set.txt` | `3108f4cad765901232b6ff39452ec2855ea7b17c1e876beea6f446a1027c6eda` |
| UCSC chain | `hg19ToHg38.over.chain.gz` | `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d` |
| UCSC liftOver | Linux executable | `80c77de53b8bbd5fec661242f24d4b2f0ac54446df6954d934d1a838927dd19c` |
| hg19 sequence | `BSgenome.Hsapiens.UCSC.hg19` 1.4.3, `extdata/single_sequences.2bit` | `234abf7647f5136d865bbfcf8d78c1d4b0d636bb7510590a38c2a6faff6d5ef2` |
| hg38 sequence | `BSgenome.Hsapiens.UCSC.hg38` 1.4.5, `extdata/single_sequences.2bit` | `561d2c9135c07c0b651fd27b04dff4660991cd7e1a74d83af667286e4bbb5b6a` |
| Model reference | GRCh38 FASTA, 195 sequences, UCSC chromosome names, indexed with an accompanying FAI | `9cce8b926416dd96b152deea85188495b75f7ac8d634cc723a017067be8702b7` |

The assembly references are used for cross-build checks. The model reference determines the final sequence windows. Check the FASTA carefully, including ambiguity codes. The original chr1 record has accession CM000663.2, length 248,956,422 and sequence MD5 `6aef897c3d6ff0c78aff06ac189178dd`. The source distribution of the local model FASTA was not independently established.

If using an indexed FASTA for an assembly reference, place its `.fai` next to it. A model index at another location can be supplied with `--fai`. For a new uncompressed FASTA, an index can be generated with `samtools faidx /path/to/file.fa`. A different assembly or masked sequence can change the results.

The input table must preserve the original allele strings. The release includes no database dump, genomic sequence, chain, liftOver executable, individual study file or trained model.
