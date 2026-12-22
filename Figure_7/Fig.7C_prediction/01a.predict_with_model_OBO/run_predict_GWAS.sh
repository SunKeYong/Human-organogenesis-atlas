source /miniconda3/etc/profile.d/conda.sh 
conda activate tangermeme 

cd /home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS

python predict_GWAS_all_celltypes.py \
  --variants GWAS_variants_fixed.csv \
  --celltypes celltypes_all.tsv \
  --genome-fa /home/oulin/chrombpnet/chrombpnet_tutorial/data/downloads/hg38.fa \
  --outdir all_celltype_Variants \
  --tangermeme-utils-path /home/oulin/HDMA/code/03-chrombpnet \
  --cuda-visible-devices 0 \
  --batch-size 64 \
  > predict_GWAS_all_celltypes.2.log 2>&1