back_bed="/home/sunkeyong/softeware/Cactus/_use/reverse_liftover_test/T101_human_to_human_Callithrix_jacchus.bed"
human_bed="/home/oulin/Human_embryo_project/FileSave/Human_and_Treeshrew_peak_save/human_keep_Final.renamed.bed"

sp="Callithrix_jacchus"

mkdir -p alignment_fraction

bedtools intersect \
  -a "$back_bed" \
  -b "$human_bed" \
  -wa -wb |
awk 'BEGIN{OFS="\t"}{
    # A = back_bed
    # $1,$2,$3,$4 = A_chr,A_start,A_end,A_peak_id

    # B = human_bed
    # $5,$6,$7,$8 = B_chr,B_start,B_end,B_peak_id

    # 只保留回到原来 peak 的 fragment
    if ($4 == $8) {
        s = ($2 > $6 ? $2 : $6)
        e = ($3 < $7 ? $3 : $7)

        if (e > s) {
            # 转成 peak 内部相对坐标
            rel_s = s - $6
            rel_e = e - $6
            print $4, rel_s, rel_e
        }
    }
}' |
sort -k1,1 -k2,2n |
bedtools merge -i - |
awk 'BEGIN{OFS="\t"}{
    cov[$1] += $3 - $2
}
END{
    for (p in cov) print p, cov[p]
}' |
sort -k1,1 \
> alignment_fraction/${sp}.aligned_bp.tsv


awk 'BEGIN{OFS="\t"}{
    print $4, $3-$2
}' "$human_bed" |
sort -k1,1 \
> human_peak_len.tsv

#awk按顺序读两个文件
#NR==FNR正在读第一个文件
awk 'BEGIN{OFS="\t"}
NR==FNR {
    cov[$1]=$2
    next
}
{
    peak=$1
    len=$2
    aligned = (peak in cov ? cov[peak] : 0)
    frac = aligned / len
    if (frac > 1) frac = 1
    print peak, aligned, len, frac
}' alignment_fraction/${sp}.aligned_bp.tsv human_peak_len.tsv \
> alignment_fraction/${sp}.alignment_fraction.tsv