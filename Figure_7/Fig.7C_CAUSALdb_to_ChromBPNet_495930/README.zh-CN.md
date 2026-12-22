# 从 CAUSALdb V2.1 到 495,930 个 ChromBPNet 变异比较

本项目复现论文使用的 **495,930 行无短横线输入文件**，版本固定在进一步核对 1,602 条记录之前。整个流程从原始 `credible_set.txt` 开始，完成 SuSiE PIP 筛选、坐标转换、参考等位基因判定、变异标准化和模型窗口核验，到输出文件为止。这里没有运行 131 个细胞类型的预测模型。

## 一次运行

在代码包根目录使用 Python 3.11 或更高版本。需要 UCSC liftOver、转换链、两版基因组序列和当时用于模型评分的 hg38 FASTA。具体文件版本及校验值见 [输入说明](docs/inputs.md)。保留压缩包内完整的 `evidence/` 目录。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v

python run_pipeline.py \
  --credible-set /data/causaldb/credible_set.txt \
  --lift-over /path/to/liftOver \
  --chain /data/chains/hg19ToHg38.over.chain.gz \
  --hg19 /data/refs/hg19.2bit \
  --hg38 /data/refs/hg38.2bit \
  --fasta /data/refs/model.hg38.fa \
  --out results
```

把示例路径替换成实际文件。默认使用与 FASTA 同名、后缀为 `.fai` 的索引。如果索引另存，增加 `--fai` 指定路径。输出目录须为新路径。程序只在所有计数和关键文件的校验值通过后才交付结果。

## 数量核对

| 步骤 | 数量 | 计数对象 |
| --- | ---: | --- |
| CAUSALdb V2.1 原始可信集表 | 36,364,484 | 研究关联记录 |
| `susie > 0.05` | 2,577,402 | 达标的研究关联记录 |
| 按 chr、bp、rsid、ea、nea 五列去重 | 631,521 | hg19 记录 |
| 排除 247 条未映射记录 | 631,274 | 成功映射的记录 |
| 单列 30 条反向链非 SNV | 631,244 | 进入后续处理的 hg38 记录 |
| 合并 EA 与 NEA 顺序互换的 133,797 条记录 | 497,447 | 变异组 |
| 暂不采用 1,500 个无法确定可靠比较的组 | 495,947 | 有支持证据的组 |
| 不同研究分别支持同一组的插入和缺失，增加 9 项 | 495,956 | 候选比较 |
| 合并标准化后相同的 4 项比较 | 495,952 | 标准版比较 |
| 排除 21 个含非 ACGT 字符的窗口和 1 个 ALT 对 ALT 比较 | **495,930** | 模型输入 |

本次没有额外要求单项研究至少有多少个变异、PIP 总和达到多少、与开放峰重叠或满足进化条件。1,500 个未解决的变异组对应 1,602 条来源记录，两者不能重复相减。

## 应用哪份文件

使用 `results/causaldb_PIP005.hg38.no_dash.tsv`。共 470,192 个 SNV、12,123 个插入和 13,615 个缺失。制表符分隔，无表头，五列依次为染色体、hg38 的 1-based 位置、allele1、allele2 和 variant_id。染色体为 chr1 至 chr22。allele1 与参考基因组一致。

对插入和缺失，程序在两个等位基因的右侧补上同一个下游碱基，保留原评分坐标。程序逐个核对补碱基前后的两条 2,114 bp 输入序列。模型输入的位置可能与左侧锚定的 VCF 位置不同。

`causaldb_PIP005.hg38.chrombpnet.tsv` 是允许空等位基因以短横线表示的 495,952 行中间表。`strict_excluded.tsv` 记录最终未纳入的 22 行。不要把两个版本拼接。

## 决策记录与适用范围

- `mapped_rows.tsv` 保留原始 hg19 行号、hg38 行号及链方向。
- `source_to_model.tsv.gz` 记录来源行、组号、判据和可用编号。标为 `study_specific` 的编号仅代表该组有研究支持的比较，不能把某个研究的方向套给其他研究。模型的 allele2 也未必是 GWAS 的 EA。
- `evidence/` 保存早期登记库支持、补查结果和原始 GWAS 已确认的方向。程序使用这些固定证据，不会重新下载各研究或重复人工判读。更换 CAUSALdb 版本、阈值或排序后，原有行号不再适用。
- `expected.json` 保存历史版本的目标计数和校验值。`QC.json` 保存本次实际结果。两份最终 TSV 已在完整重跑中逐字节核对，全部 631,244 条来源记录的归属和对应编号也与历史版本一致。

详见 [英文方法](docs/methods.md)、[证据说明](docs/evidence.md) 和 [英文首页](README.md)。
