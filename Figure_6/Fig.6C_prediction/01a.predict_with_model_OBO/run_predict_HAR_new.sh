cd /home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_HAR

nohup python predict_with_model_OBO/predict_HAR_all_celltypes_2.py \
  --variants new_files/HAR.1bp.human_substitutions.tsv2 \
  --celltypes predict_with_model_OBO/celltypes_all.tsv \
  --genome-fa /home/oulin/chrombpnet/chrombpnet_tutorial/data/downloads/hg38.fa \
  --outdir all_celltype_HAR_Variants_2 \
  --tangermeme-utils-path /home/oulin/HDMA/code/03-chrombpnet \
  --cuda-visible-devices 0 \
  --batch-size 64 \
  > predict_with_model_OBO/predict_HAR_all_celltypes_2.2.log 2>&1