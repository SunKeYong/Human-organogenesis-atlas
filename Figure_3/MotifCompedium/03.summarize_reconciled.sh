#!/usr/bin/env bash
#python summarize_reconciled.py INPUTS.tsv ANNOTATION.tsv OUTPUT_DIR [PEAK_COUNTS.tsv]

set -euo pipefail


INPUTS="/home/oulin/chrombpnet/chrombpnet_use_snakefile/qc_metrics/human/reconciled_output_dir.tsv"
ANNOTATION="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_MotifCompendium/output/threshold_90_recforce_95/motifcompendium_cluster_filtered_edited0927_metadata.tsv"
OUTPUT_DIR="/home/oulin/chrombpnet/chrombpnet_use_snakefile/qc_metrics/human/summarize_reconciled"
PEAK_COUNTS="/home/oulin/chrombpnet/chrombpnet_use_snakefile/qc_metrics/human/peak_counts.tsv"

mkdir -p $OUTPUT_DIR
# 获取当前日期和时间（格式：YYYY-MM-DD_HH-MM-SS）
current_time=$(date +"%Y-%m-%d_%H-%M-%S")
log_file="/home/oulin/chrombpnet/chrombpnet_use_snakefile/summarize_reconciled_${current_time}.log"
exec > "$log_file" 2>&1

python summarize_reconciled.py \
    $INPUTS \
    $ANNOTATION \
    $OUTPUT_DIR \
    $PEAK_COUNTS