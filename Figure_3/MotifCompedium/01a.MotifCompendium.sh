#!/bin/bash
source /miniconda3/etc/profile.d/conda.sh 
conda activate motifcompendium-gpu 

# 获取当前日期和时间（格式：YYYY-MM-DD_HH-MM-SS）
current_time=$(date +"%Y-%m-%d_%H-%M-%S")
# 定义日志文件路径
log_file="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_MotifCompendium/log_MotifCompendium_$current_time.log"


# 将所有输出（stdout 和 stderr）重定向到日志文件
#/dev/null 是一个特殊的虚拟设备文件，通常被称为 "位桶" 或 "黑洞",丢弃一切写入它的数据
#exec > >(tee -a "$log_file" > /dev/null) 2>&1 #所有输出（正常和错误）都被完美地记录到 $log_file 日志文件中，屏幕上不会显示任何内容
#exec > >(tee -a "$log_file") 2>&1
exec > "$log_file" 2>&1

# 获取当前脚本的 PID
script_pid=$$

# 输出日志信息
echo "Comment:MotifCompendium,test"
echo "Processing started at $(date)"
echo "Log file: $log_file"
echo "Script PID: $script_pid"  # 记录PID，便于查找和杀死命令

#设置路径
pipeline_dir="/home/oulin/software/MotifCompendium/pipeline"
output_dir="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_MotifCompendium/output"

base="/home/oulin/chrombpnet/chrombpnet_use_snakefile"
dirs=(
    "Hs_C1CNS_neurons"
    "Hs_C2Epi"
    "Hs_C3Erythroid"
    "Hs_C4Eye"
    "Hs_C6Mesoderm"
    "Hs_C7Muscle_cells"
    "Hs_C8NOE"
    "Hs_C9PNS"
    "Hs_C10white_blood_cells"
    "Hs_C11Endothelium"
)

h5s=()
names=()

for dir in "${dirs[@]}"; do

    tfmodisco_dir="${base}/${dir}/output/predict/tfmodisco"

    for h5 in "${tfmodisco_dir}"/C*.*/*_counts_modisco_results.h5; do
        [[ -e "$h5" ]] || continue
        h5s+=("$h5")
        # 提取细胞类型名称
        # 例如：
        # /.../tfmodisco/C10.14/C10.14_counts_modisco_results.h5
        # dirname -> /.../tfmodisco/C10.14
        # basename -> C10.14
        celltype=$(basename "$(dirname "$h5")")
        names+=("$celltype")
    done

done

h5s+=(
    "/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_predicting/tfmodisco/counts/peaks_modisco_results.h5"
    "/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_predicting/tfmodisco/counts/peaks_counts_modisco_results.h5"
)
names+=(
  "C6.2"
  "C5.1"
)

# 查看所有文件
printf '%s\n' "${h5s[@]}"
printf '%s\n' "${names[@]}"
# 查看 h5 文件总数量
echo "Total number of h5 files: ${#h5s[@]}"
echo "Total number of celltypes: ${#names[@]}"

#运行MotifCompendium pipeline
python ${pipeline_dir}/pipeline.py \
    -o ${output_dir}/threshold_90 \
    -ih ${h5s[@]} \
    -in ${names[@]} \
    -m "/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_MotifCompendium/Hs_metadata.csv" \
    -r "${pipeline_dir}/data/MotifCompendium-Database-Human.meme.txt" \
    --strict-filter \
    --sim-threshold 0.90 \
    --sim-threshold-force 0.95 \
    --cluster-recursive \
    --html-motif-table \
    --html-motif-removed \
    --html-cluster-table \
    --html-cluster-removed \
    --html-motif-collection \
    --quality \
    -ch 2048 \
    -cp 32 \
    -g \
    -t \
    -v \
    --var-chunk