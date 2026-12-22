source /miniconda3/etc/profile.d/conda.sh 
conda activate tangermeme 

cd /home/oulin/chrombpnet/chrombpnet_use_snakefile/Hs_GWAS

python predict_GWAS_all_celltypes.py \
  --variants ./New_version_261207/causaldb_PIP005.hg38.no_dash.tsv \
  --celltypes ./New_version_261207/all.celltypes.tsv \
  --genome-fa /home/oulin/chrombpnet/chrombpnet_tutorial/data/downloads/hg38.fa \
  --outdir ./New_version_261207/all_celltype_Variants \
  --tangermeme-utils-path /home/oulin/HDMA/code/03-chrombpnet \
  --cuda-visible-devices 0 \
  --batch-size 2048 \
  > predict_GWAS_all_celltypes.new1.log 2>&1
