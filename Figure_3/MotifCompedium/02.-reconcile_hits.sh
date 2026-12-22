#!/usr/bin/env bash
set -euo pipefail

# 修改下面三项
script="/home/oulin/chrombpnet/chrombpnet_use_snakefile/06b-reconcile_hits.py"
annotation="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_MotifCompendium/output/threshold_90_recforce_95/motifcompendium_cluster_filtered_edited0927_metadata.tsv"

base_dir="/home/oulin/chrombpnet/chrombpnet_use_snakefile"

declare -A CELL_GROUPS
CELL_GROUPS["Hs_C1CNS_neurons"]="C1.1 C1.2 C1.3 C1.4 C1.5 C1.6 C1.7 C1.8 C1.9 C1.10 C1.11 C1.12 C1.13 C1.14 C1.15 C1.16 C1.17 C1.19 C1.20 C1.21 C1.22 C1.23 C1.24"
CELL_GROUPS["Hs_C2Epi"]="C2.1 C2.2 C2.3 C2.4 C2.5 C2.6 C2.7 C2.8 C2.9 C2.10 C2.11 C2.12 C2.13 C2.14 C2.15 C2.16 C2.17 C2.19 C2.20 C2.21 C2.22 C2.23 C2.24 C2.25 C2.26"
CELL_GROUPS["Hs_C3Erythroid"]="C3.2 C3.3 C3.4 C3.5"
CELL_GROUPS["Hs_C4Eye"]="C4.1 C4.2 C4.3 C4.4 C4.5 C4.7"
CELL_GROUPS["Hs_C6Mesoderm"]="C6.1 C6.3 C6.4 C6.5 C6.6 C6.7 C6.8 C6.9 C6.10 C6.11 C6.12 C6.13 C6.14 C6.15 C6.16 C6.17"
CELL_GROUPS["Hs_C7Muscle_cells"]="C7.1 C7.3"
CELL_GROUPS["Hs_C8NOE"]="C8.1 C8.2 C8.3 C8.4 C8.5 C8.6 C8.7 C8.8 C8.9 C8.10 C8.11 C8.12 C8.13 C8.14 C8.16"
CELL_GROUPS["Hs_C9PNS"]="C9.1 C9.2 C9.3 C9.4 C9.5 C9.7 C9.8 C9.9"
CELL_GROUPS["Hs_C10white_blood_cells"]="C10.1 C10.3 C10.4 C10.5 C10.6 C10.7 C10.8 C10.9 C10.10 C10.11 C10.12 C10.13 C10.14"
CELL_GROUPS["Hs_C11Endothelium"]="C11.2 C11.3 C11.4 C11.5 C11.6 C11.7 C11.8 C11.9"

for majortype in "${!CELL_GROUPS[@]}"
do
    for subtype in ${CELL_GROUPS[$majortype]}
    do
        echo "=============================="
        echo "Running ${majortype} ${subtype}"
        echo "=============================="

        finemo_dir="$base_dir/$majortype/output/predict/finemo_mc/$subtype"
        out_dir="${finemo_dir}/hCONDEL_reconciled_output"
        mkdir -p "$out_dir"

        python "$script" \
            --hits "${finemo_dir}/hCONDEL_hit_call/hits_unique.tsv" \
            --recall "${finemo_dir}/hCONDEL_report/motif_report.tsv" \
            --hits2 "${finemo_dir}/hCONDEL_hit_call_noncomposite/hits_unique.tsv" \
            --recall2 "${finemo_dir}/hCONDEL_report_noncomposite/motif_report.tsv" \
            --merged-motif-anno "$annotation" \
            --out-dir "$out_dir" \
            --cor-threshold 0.9 \
            --overlap-distance 3 \
            --reconcile-by "hit_correlation" \
            > "$out_dir/run_reconcile_hits.log" 2>&1
    done
done