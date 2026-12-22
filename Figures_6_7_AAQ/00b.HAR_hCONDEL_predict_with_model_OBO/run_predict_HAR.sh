#!/usr/bin/env bash
set -euo pipefail
cd /home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR/New_version_HAR_261217

nohup python predict_HAR_all_celltypes_2.py \
  --variants HAR.SNV.hg38.tsv2 \
  --celltypes celltypes_all_new1.tsv \
  --genome-fa /home/oulin/chrombpnet/chrombpnet_tutorial/data/downloads/hg38.fa \
  --outdir all_celltype_HAR_Variants_new1 \
  --tangermeme-utils-path /home/oulin/HDMA/code/03-chrombpnet \
  --cuda-visible-devices 0 \
  --batch-size 512 \
  > predict_HAR_all_celltypes_new1.log 2>&1
