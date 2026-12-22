#!/bin/bash
#module load cuda/11.2.2
#module load cudnn/8.1.0.77

test=$1

if [ "$test" = "dry" ]; then
    snakemake -n  --configfile inputs.yaml --cores 32 --jobs 1 --latency-wait 10 --rerun-incomplete
else
    snakemake  --configfile inputs.yaml --cores 32 --jobs 1 --latency-wait 10 --rerun-incomplete
fi

## getting the K562 pretrained bias model (bulk K562 ATAC)
# wget https://storage.googleapis.com/chrombpnet_data/input_files/bias_models/ATAC/ENCSR868FGK_bias_fold_0.h5 -O output/model_bias/ENCSR868FGK_bias_fold_0.h5
