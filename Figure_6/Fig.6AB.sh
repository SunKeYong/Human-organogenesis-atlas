

bedtools intersect -a human_keep_Final.3C.bed -b HAR.bed -wo | awk '{ if ($NF >= 10) print $1"\t"$2"\t"$3 }' | sort -u > ./results/HE.HAR.10bp.bed
bedtools intersect -a human_keep_Final.3C.bed -b HAQERs.bed -wo | awk '{ if ($NF >= 10) print $1"\t"$2"\t"$3 }' | sort -u > ./results/HE.HAQER.10bp.bed

bedtools intersect -b human_keep_Final.3C.bed -a HAR.hg38.bed -wo | awk '{ if ($NF >= 10) print $1"\t"$2"\t"$3 }' | sort -u > ./results/HAR.HE.10bp.bed
bedtools intersect -b human_keep_Final.3C.bed -a HAQERs.bed -wo | awk '{ if ($NF >= 10) print $1"\t"$2"\t"$3 }' | sort -u > ./results/HAQER.HE.10bp.bed

bedtools intersect -a human_keep_Final.3C.bed -b hCONDEL.bed -u > ./results/HE.hCONDEL.bed
bedtools intersect -b human_keep_Final.3C.bed -a hCONDEL.bed -u > ./results/hCONDEL.HE.bed
