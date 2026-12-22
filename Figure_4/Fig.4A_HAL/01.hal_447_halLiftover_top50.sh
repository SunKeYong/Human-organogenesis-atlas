#批量 liftover 到所有物种：
# 用 halStats --genomes 提取 .hal 里所有 genome 名字； 
# 去掉源物种，比如 Homo_sapiens； 
# 对每个目标物种循环运行 halLiftover；

cd /home/oulin/hal_447
export PATH="/home/oulin/software/Cactus/cactus-bin-v3.0.1/bin:$PATH"

HAL=/home/oulin/hal_447/hal_file/447-mammalian-2022v1.hal
SRC=Homo_sapiens
renamed_BED=/home/oulin/Human_embryo_project_T250614/FileSave/Human_and_Treeshrew_peak_save/human_keep_Final.renamed.bed
OUTDIR=liftover_all_species

export HAL SRC renamed_BED OUTDIR
parallel -j 5 '
    echo "Liftover ${SRC} -> {}"

    halLiftover \
        "$HAL" \
        "$SRC" \
        "$renamed_BED" \
        {} \
        "${OUTDIR}/human_to_{}.bed"

' :::: target_genomes_top50.txt