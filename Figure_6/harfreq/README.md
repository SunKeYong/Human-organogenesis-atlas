# HAR 单碱基差异提取

入口为上一级目录的 `HAR_variation_info.py`。保留入口与同级 `harfreq/` 目录即可。脚本独立于 R 会话。

## 在集群复现

在 Base 环境运行下列命令。默认读集群已有的 gnomAD 计数，不联网。

```bash
umask 022
cd /home/sunkeyong/Human_em/Process_data_for_publish/Code
/miniconda3/bin/python -B HAR_variation_info.py
```

默认输出 `../Ckeck_list5/HAR_variation_info.tsv`。使用 `--out` 指定其他路径。程序保留已有的不同内容文件，遇到同名且内容相同的文件只报告校验结果。发布目录 `Files` 下的原表无需参与计算。

## 输入

输入根目录默认为 `/home/sunkeyong/Multispecies_analysis/HAR_and_HAQERs`，可通过 `--root` 修改。以下路径均相对此目录。

- `HAR_Variants_Calling/HAR.merged.sort.unique.merged.hg38.bed` 为合并后的 hg38 BED4，区间互不重叠，第四列为唯一标签。
- `Ape_Genome/Genome_files/human_hg38.fa` 和 `Ape_Genome/Genome_files/panTro6.fa` 为两套参考序列，旁边应有同名的 `.fai` 索引。
- `Ape_Genome/chain_files/hg38ToPanTro6.over.chain` 为 UCSC 比对链。
- `HAR_Variants_Calling/hg38_vs_panTro6/minMatch/0.99/gnomAD_v4.1_genomes/results/` 下的 `gnomAD.v4.1.genomes.alleles.tsv` 和 `gnomAD.v4.1.genomes.all_sites_AN.tsv` 为该批位点的等位基因计数和分人群全位点 AN。默认模式会核对两表的校验值以及全位点表的坐标集合。

## 计算和核对

1. `alignment.py` 将每个 HAR 与 chain 中无缺口的配对块求交。BED 采用 0-based 半开区间。以 hg38 区间长度为分母，要求单条链上配对的长度占比至少为 99%。负链的黑猩猩序列先反向互补。仅报告双方均为 A/C/G/T 且不同的碱基对。
2. `frequency.py` 使用 gnomAD v4.1 Genomes 的 AFR、AMR、EAS、NFE、SAS 五个分组。各组参考碱基频率为 1 − Σ(AC/AN)，每个通过过滤的单碱基 ALT 使用自己的分母。取五组估计值的最小值作为 `REF_FREQ`。没有 PASS SNV 时，五组全位点 AN 均为正才记 1。保留缺失值为 `.` 的行，不按频率筛选。
3. 输出为九列 TSV。hg38 和 panTro6 位置均按各自正链从 1 开始编号。REF 为 hg38，ALT 为按人正链定向的 panTro6。INFO 保留 HAR 别名、黑猩猩坐标、链方向、链编号以及到无缺口块最近端点的距离。单纯的参考序列差异不能确定变化发生在哪条谱系，也不能证明在人群中固定。

原数据中共有 3,167 个 HAR，3,021 个通过覆盖率筛选，3,013 个含单碱基差异。发布表包含 16,326 行数据，19 行 REF_FREQ 缺失。原表 SHA-256 为 `1bbf044fadf1037aff8271ee4c1916d6c1955e132d91db5d23be06283a691275`。

## 可选的 gnomAD 公开数据获取

在其他环境使用 Python 3.10 或更高版本。离线模式只依赖 pysam。完整依赖见 `harfreq/requirements.txt`。如需从公开数据源提取计数，在 Code 目录运行下列命令。

```bash
umask 022
/miniconda3/bin/python -B HAR_variation_info.py --download-gnomad --out ../Ckeck_list5/HAR_variation_gnomAD.tsv
```

该模式使用 `remote.py`、`sites.py` 和 `allele_numbers.py` 分段读取 gnomAD v4.1 Genomes VCF 和 Hail 全位点表，需要 HTTPS 访问公共数据。缓存保存在输出目录下的 `gnomAD_v4.1_cache/`。同一位点集可复用缓存，换位点集时请使用另一个输出目录。数据来源和文件格式见 [UCSC chain](https://genome.ucsc.edu/goldenPath/help/chain.html) 和 [gnomAD v4.1](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/)。
