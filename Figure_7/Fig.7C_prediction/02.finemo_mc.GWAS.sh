#!/bin/bash
source /miniconda3/etc/profile.d/conda.sh 
conda activate Finemo

# 获取当前日期和时间（格式：YYYY-MM-DD_HH-MM-SS）
current_time=$(date +"%Y-%m-%d_%H-%M-%S")
# 定义日志文件路径
log_file="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/log_$current_time.log"


# 将所有输出（stdout 和 stderr）重定向到日志文件
#/dev/null 是一个特殊的虚拟设备文件，通常被称为 "位桶" 或 "黑洞",丢弃一切写入它的数据
#exec > >(tee -a "$log_file" > /dev/null) 2>&1 #所有输出（正常和错误）都被完美地记录到 $log_file 日志文件中，屏幕上不会显示任何内容
#exec > >(tee -a "$log_file") 2>&1
exec > "$log_file" 2>&1

# 获取当前脚本的 PID
script_pid=$$

# 输出日志信息
echo "Comment:chrombpnet,test,preprocessing"
echo "Processing started at $(date)"
echo "Log file: $log_file"
echo "Script PID: $script_pid"  # 记录PID，便于查找和杀死命令

#设置环境变量,发现chrombpnet可执行脚本被安装到了/home/oulin/.local/bin里
#PATH：查找可执行文件；LD_LIBRARY_PATH：查找共享库文件（.so 文件）
echo $PATH
export PATH="/home/oulin/.local/bin:$CONDA_PREFIX/bin:$PATH"
echo $PATH
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib
echo $LD_LIBRARY_PATH
#先在镜像中安装 pycairo
#conda install -y -c conda-forge pycairo

#先简单测试一下gpu是否可用

python -c "
import torch
print('PyTorch 版本:', torch.__version__)
print('CUDA 是否可用:', torch.cuda.is_available())
print('GPU 数量:', torch.cuda.device_count())
if torch.cuda.is_available():
    for i in range(torch.cuda.device_count()):
        print(f'GPU {i}: {torch.cuda.get_device_name(i)}')
else:
    print('未检测到 GPU 设备')
"
#python -c "
#import tensorflow as tf
#print('GPU 设备:', tf.config.list_physical_devices('GPU'))

# 创建一个简单的计算任务在GPU上运行
#with tf.device('/GPU:0'):
#    a = tf.constant([[1.0, 2.0], [3.0, 4.0]])
 #   b = tf.constant([[1.0, 1.0], [0.0, 1.0]])
  #  c = tf.matmul(a, b)
   # print('矩阵乘法结果:', c)
    #print('张量所在设备:', c.device)
#"

#第一次搭建环境时需要做的一次性操作
#cd /home/oulin/chrombpnet/
#git clone https://github.com/kundajelab/chrombpnet.git
#pip install -e chrombpnet

base_dir="/home/oulin/chrombpnet/chrombpnet_use_snakefile"
counts_score_h5_dir="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS/GWAS_finemo/GWAS_counts_scores_h5"

mc_h5="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_MotifCompendium/output/threshold_90_recforce_95/motifcompendium_cluster_filtered_edited0927_modisco.h5"
mc_noncomposite_h5="/home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_MotifCompendium/output/threshold_90_recforce_95/motifcompendium_cluster_filtered_edited0927_noncomposite_modisco.h5"

finemo_function(){
    local majortype=$1 #声明局部变量。把函数的第一个位置参数赋给它。
    local subtype=$2

    finemo_dir="${base_dir}/${majortype}/output/predict/finemo_mc/${subtype}"
    mkdir -p ${finemo_dir}

    #tfmodisco_dir="${base_dir}/${majortype}/output/predict/tfmodisco/${subtype}"

    #Preprocessing,transform input contributions and sequences into a compressed .npz file for quick loading
    #human的peak文件有经过blacklist过滤
    finemo extract-regions-chrombpnet-h5 \
        -c ${counts_score_h5_dir}/GWAS_${subtype}_counts_scores.h5 \
        -o ${finemo_dir}/${subtype}_GWAS_counts_finemo \
        -p ${counts_score_h5_dir}/GWAS_${subtype}_counts_scores.variants.narrowPeak \
        -w 1000
    echo "finish preprocessing"

    #Hit Calling(只有这一步用gpu)
    mkdir -p ${finemo_dir}/GWAS_hit_call
    finemo call-hits -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
        -m ${mc_h5} \
        -o ${finemo_dir}/GWAS_hit_call \
        -t 0.3 \
        -l 0.8 \
        -b 1000 \
        -J
    echo "finish hit calling"

    mkdir -p ${finemo_dir}/GWAS_hit_call_noncomposite
    finemo call-hits -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
        -m ${mc_noncomposite_h5} \
        -o ${finemo_dir}/GWAS_hit_call_noncomposite \
        -t 0.3 \
        -l 0.8 \
        -b 1000 \
        -J
    echo "finish noncompositehit calling"

    #Output reporting
    mkdir -p ${finemo_dir}/GWAS_report
    finemo report -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
        -H ${finemo_dir}/GWAS_hit_call \
        -o ${finemo_dir}/GWAS_report \
        -W 400 \
        -n \
        -s
    echo "finish reporting"

    mkdir -p ${finemo_dir}/GWAS_report_noncomposite
    finemo report -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
        -H ${finemo_dir}/GWAS_hit_call_noncomposite \
        -o ${finemo_dir}/GWAS_report_noncomposite \
        -W 400 \
        -n \
        -s
    echo "finish noncomposite reporting"

}


main(){
    finemo_function "Hs_C1CNS_neurons" "C1.18"
    finemo_function "Hs_C2Epi" "C2.18"
    finemo_function "Hs_C3Erythroid" "C3.1"
    finemo_function "Hs_C4Eye" "C4.6"
    finemo_function "Hs_C7Muscle_cells" "C7.2"
    finemo_function "Hs_C8NOE" "C8.15"
    finemo_function "Hs_C9PNS" "C9.6"
    finemo_function "Hs_C10white_blood_cells" "C10.2"
    finemo_function "Hs_C11Endothelium" "C11.1"
}

main

# C5.1
subtype="C5.1"
cell_dir="/home/oulin/chrombpnet/chrombpnet_hepatocytes/chrombpnet_model_predicting"
finemo_dir=${cell_dir}/finemo_mc/GWAS
#tfmodisco_file=${cell_dir}/tfmodisco/counts/peaks_counts_modisco_results.h5
mkdir -p ${finemo_dir}

finemo extract-regions-chrombpnet-h5 \
    -c ${counts_score_h5_dir}/GWAS_${subtype}_counts_scores.h5 \
    -o ${finemo_dir}/${subtype}_GWAS_counts_finemo \
    -p ${counts_score_h5_dir}/GWAS_${subtype}_counts_scores.variants.narrowPeak \
    -w 1000
echo "finish preprocessing"

#Hit Calling(只有这一步用gpu)
mkdir -p ${finemo_dir}/GWAS_hit_call
finemo call-hits -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
    -m ${mc_h5} \
    -o ${finemo_dir}/GWAS_hit_call \
    -t 0.3 \
    -l 0.8 \
    -b 1000 \
    -J
echo "finish hit calling"

mkdir -p ${finemo_dir}/GWAS_hit_call_noncomposite
finemo call-hits -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
    -m ${mc_noncomposite_h5} \
    -o ${finemo_dir}/GWAS_hit_call_noncomposite \
    -t 0.3 \
    -l 0.8 \
    -b 1000 \
    -J
echo "finish noncomposite hit calling"

#Output reporting
mkdir -p ${finemo_dir}/GWAS_report
finemo report -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
    -H ${finemo_dir}/GWAS_hit_call \
    -o ${finemo_dir}/GWAS_report \
    -W 400 \
    -n \
    -s
echo "finish reporting"

mkdir -p ${finemo_dir}/GWAS_report_noncomposite
finemo report -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
    -H ${finemo_dir}/GWAS_hit_call_noncomposite \
    -o ${finemo_dir}/GWAS_report_noncomposite \
    -W 400 \
    -n \
    -s
echo "finish noncomposite reporting"

# C6.2
subtype="C6.2"
cell_dir="/home/oulin/chrombpnet/chromnpnet_cardiomyocytes/peak_from_ArchR_1000bp/chrombpnet_model_predicting"
finemo_dir=${cell_dir}/finemo_mc/GWAS
#tfmodisco_file=${cell_dir}/tfmodisco/counts/peaks_modisco_results.h5
mkdir -p ${finemo_dir}

finemo extract-regions-chrombpnet-h5 \
    -c ${counts_score_h5_dir}/GWAS_${subtype}_counts_scores.h5 \
    -o ${finemo_dir}/${subtype}_GWAS_counts_finemo \
    -p ${counts_score_h5_dir}/GWAS_${subtype}_counts_scores.variants.narrowPeak \
    -w 1000
echo "finish preprocessing"

#Hit Calling(只有这一步用gpu)
mkdir -p ${finemo_dir}/GWAS_hit_call
finemo call-hits -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
    -m ${mc_h5} \
    -o ${finemo_dir}/GWAS_hit_call \
    -t 0.3 \
    -l 0.8 \
    -b 1000 \
    -J
echo "finish hit calling"

mkdir -p ${finemo_dir}/GWAS_hit_call_noncomposite
finemo call-hits -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
    -m ${mc_noncomposite_h5} \
    -o ${finemo_dir}/GWAS_hit_call_noncomposite \
    -t 0.3 \
    -l 0.8 \
    -b 1000 \
    -J
echo "finish noncomposite hit calling"

#Output reporting
mkdir -p ${finemo_dir}/GWAS_report
finemo report -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
    -H ${finemo_dir}/GWAS_hit_call \
    -o ${finemo_dir}/GWAS_report \
    -W 400 \
    -n \
    -s
echo "finish reporting"

mkdir -p ${finemo_dir}/GWAS_report_noncomposite
finemo report -r ${finemo_dir}/${subtype}_GWAS_counts_finemo.npz \
    -H ${finemo_dir}/GWAS_hit_call_noncomposite \
    -o ${finemo_dir}/GWAS_report_noncomposite \
    -W 400 \
    -n \
    -s
echo "finish noncomposite reporting"
