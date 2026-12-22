#!/bin/bash
source /miniconda3/etc/profile.d/conda.sh 
conda activate tangermeme 
# 获取当前日期和时间（格式：YYYY-MM-DD_HH-MM-SS）
current_time=$(date +"%Y-%m-%d_%H-%M-%S")
# 定义日志文件路径
log_file="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/GWAS_finemo/log_$current_time.log"

# 将所有输出（stdout 和 stderr）重定向到日志文件
#/dev/null 是一个特殊的虚拟设备文件，通常被称为 "位桶" 或 "黑洞",丢弃一切写入它的数据
#exec > >(tee -a "$log_file" > /dev/null) 2>&1 #所有输出（正常和错误）都被完美地记录到 $log_file 日志文件中，屏幕上不会显示任何内容
#exec > >(tee -a "$log_file") 2>&1
exec > "$log_file" 2>&1

cd /home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS
# ==========================
# major celltype
# ==========================

declare -A CELL_GROUPS
CELL_GROUPS["Hs_C1CNS_neurons"]="C1.18"
CELL_GROUPS["Hs_C2Epi"]="C2.18"
CELL_GROUPS["Hs_C3Erythroid"]="C3.1"
CELL_GROUPS["Hs_C4Eye"]="C4.6"
CELL_GROUPS["Hs_C7Muscle_cells"]="C7.2"
CELL_GROUPS["Hs_C8NOE"]="C8.15"
CELL_GROUPS["Hs_C9PNS"]="C9.6"
CELL_GROUPS["Hs_C10white_blood_cells"]="C10.2"
CELL_GROUPS["Hs_C11Endothelium"]="C11.1"

for major in "${!CELL_GROUPS[@]}"
do
    for subtype in ${CELL_GROUPS[$major]}
    do
        echo "=============================="
        echo "Running ${major} ${subtype}"
        echo "=============================="

        python generate_counts_scores_h5.py \
        --variants ./GWAS_finemo/GWAS_variants_for_generate_counts_scores_h5.tsv \
        --genome /home/oulin/chrombpnet/chrombpnet_tutorial/data/downloads/hg38.fa \
        --models \
        /home/oulin/chrombpnet/chrombpnet_use_snakefile/${major}/output/models/fold_0/${subtype}/models/chrombpnet_nobias.h5 \
        /home/oulin/chrombpnet/chrombpnet_use_snakefile/${major}/output/models/fold_1/${subtype}/models/chrombpnet_nobias.h5 \
        /home/oulin/chrombpnet/chrombpnet_use_snakefile/${major}/output/models/fold_2/${subtype}/models/chrombpnet_nobias.h5 \
        /home/oulin/chrombpnet/chrombpnet_use_snakefile/${major}/output/models/fold_3/${subtype}/models/chrombpnet_nobias.h5 \
        /home/oulin/chrombpnet/chrombpnet_use_snakefile/${major}/output/models/fold_4/${subtype}/models/chrombpnet_nobias.h5 \
        --output "./GWAS_finemo/GWAS_counts_scores_h5/GWAS_${subtype}_counts_scores.h5" \
        --batch_size 32

    done
done


SUBTYPE="C5.1"
python generate_counts_scores_h5.py \
--variants ./GWAS_finemo/GWAS_variants_for_generate_counts_scores_h5.tsv \
--genome /home/oulin/chrombpnet/chrombpnet_tutorial/data/downloads/hg38.fa \
--models \
"/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_training/bias_model_fibroblast05/fold_0/models/chrombpnet_nobias.h5" \
"/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_training/bias_model_fibroblast05/fold_1/models/chrombpnet_nobias.h5" \
"/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_training/bias_model_fibroblast05/fold_2/models/chrombpnet_nobias.h5" \
"/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_training/bias_model_fibroblast05/fold_3/models/chrombpnet_nobias.h5" \
"/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_training/bias_model_fibroblast05/fold_4/models/chrombpnet_nobias.h5" \
--output "./GWAS_finemo/GWAS_counts_scores_h5/GWAS_${SUBTYPE}_counts_scores.h5" \
--batch_size 32


SUBTYPE="C6.2"
python generate_counts_scores_h5.py \
--variants ./GWAS_finemo/GWAS_variants_for_generate_counts_scores_h5.tsv \
--genome /home/oulin/chrombpnet/chrombpnet_tutorial/data/downloads/hg38.fa \
--models \
"/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_training/bias_model_fibroblast05/fold_0/models/chrombpnet_nobias.h5" \
"/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_training/bias_model_fibroblast05/fold_1/models/chrombpnet_nobias.h5" \
"/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_training/bias_model_fibroblast05/fold_2/models/chrombpnet_nobias.h5" \
"/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_training/bias_model_fibroblast05/fold_3/models/chrombpnet_nobias.h5" \
"/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_training/bias_model_fibroblast05/fold_4/models/chrombpnet_nobias.h5" \
--output "./GWAS_finemo/GWAS_counts_scores_h5/GWAS_${SUBTYPE}_counts_scores.h5" \
--batch_size 32