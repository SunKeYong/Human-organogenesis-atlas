"""Usage: python summarize_reconciled.py INPUTS.tsv ANNOTATION.tsv OUTPUT_DIR [PEAK_COUNTS.tsv]
INPUTS columns: majortype, subtype, reconciled_dir.
PEAK_COUNTS columns: majortype, subtype, n_input_peaks (other columns allowed).
| 表达式 | 内容 |
| `sys.argv[0]` | 脚本名称 |
| `sys.argv[1]` | 每个 subtype 的结果目录清单 |
| `sys.argv[2]` | 共用 motif 注释表 |
| `sys.argv[3]` | 输出目录 |
| `sys.argv[4]` | （可选） peak 数量表 |
"""
from pathlib import Path #处理目录和文件路径
import sys #读取运行脚本时传入的参数
import pandas as pd #读取、分组和合并表格

#参数数量不对时，显示脚本开头的使用说明并退出。
if len(sys.argv) not in (4, 5):
    raise SystemExit(__doc__)
manifest, annotation, out = map(Path, sys.argv[1:4]) #取前三项输入路径，转换为 Path 对象
inputs = pd.read_csv(manifest, sep='\t', dtype=str,
                     usecols=['majortype', 'subtype', 'reconciled_dir'])
#检查缺失和重复：三列不能有缺失值，同一个 majortype + subtype 不能重复出现
if inputs.empty or inputs.isna().any().any() or inputs.duplicated(['majortype', 'subtype']).any():
    raise ValueError('Input list must be nonempty, complete, and unique by majortype/subtype.')
meta = pd.read_csv(annotation, sep='\t', usecols=['annotation3', 'manual'])
meta = meta.rename(columns={'annotation3': 'motif_name', 'manual': 'category'})
if meta.isna().any().any() or meta['motif_name'].duplicated().any():
    raise ValueError('Annotation names must be unique; names/categories cannot be missing.')

classes = ['pos_patterns', 'neg_patterns']
with_peaks = len(sys.argv) == 5 #判断是否提供peak 数量表
cell_rows, motif_tables = [], []
for row in inputs.itertuples(index=False): #逐个处理细胞类型
    directory = Path(row.reconciled_dir).expanduser() #把目录字符串转换成路径对象。.expanduser() 会将 ~/ 展开成用户目录
    print(f'Reading {row.majortype}/{row.subtype}', flush=True) #flush=True 让内容及时写入日志
    motifs = pd.read_csv(directory / 'hits_per_motif.tsv', sep='\t',
                         usecols=['motif_name', 'pattern_class', 'count'])
    stats = pd.read_csv(directory / 'hits_per_peak.tsv', sep='\t')

    hits = pd.read_csv(directory / 'hits_unique.reconciled.tsv', sep='\t',
                           usecols=['peak_id', 'pattern_class'])

    for cls in ['pos_patterns', 'neg_patterns', 'all']: #依次进行三次统计
        selected = motifs if cls == 'all' else motifs[motifs['pattern_class'] == cls]
        total = selected['count'].sum()
        median = stats.at[0, f'median_{cls}']
        
        selected_hits = hits if cls == 'all' else hits[hits['pattern_class'] == cls]
        if len(selected_hits) != total:
            raise ValueError(f'{directory}: hits and motif counts disagree for {cls}')
        n_hit_peaks = selected_hits['peak_id'].nunique()
        cell_rows.append(dict(
            majortype=row.majortype, subtype=row.subtype, pattern_class=cls,
            total_instances=total, median_instances_per_hit_peak=median,
            n_peaks_with_instances=n_hit_peaks,
        ))
    motifs['majortype'], motifs['subtype'] = row.majortype, row.subtype
    motif_tables.append(motifs)

cells = pd.DataFrame(cell_rows)
if with_peaks:
    peaks = pd.read_csv(sys.argv[4], sep='\t',
                        dtype={'majortype': str, 'subtype': str},
                        usecols=['majortype', 'subtype', 'n_input_peaks'])
    cells = cells.merge(peaks, on=['majortype', 'subtype'], how='left', validate='many_to_one') #validate="many_to_one" 要求右侧 peak 表中，每个 subtype 只有一条对应记录，不能重复
    n = cells['n_input_peaks']
    if n.isna().any() or (n <= 0).any() or (n % 1 != 0).any():
        raise ValueError('Each selected subtype needs a positive integer input peak count.')
    if (cells['n_peaks_with_instances'] > n).any():
        raise ValueError('Hit peak count exceeds input peak count.')
    cells['proportion_peaks'] = cells['n_peaks_with_instances'] / n
else:
    cells['n_input_peaks'] = float('nan')
    cells['proportion_peaks'] = float('nan')
    print('No peak-count table: peak coverage and proportions are NA.')

long = pd.concat(motif_tables, ignore_index=True) #把每个 subtype 的 motif 表上下拼接，ignore_index=True 表示重新生成连续行索引
totals = long.groupby('motif_name')['count'].sum().rename('total_instances').reset_index() #计算motif跨细胞类型的总instances。.reset_index()转回普通表格
summary = meta.merge(totals, on='motif_name', how='left', validate='one_to_one') #将总数连接到 annotation 表
summary['total_instances'] = summary['total_instances'].fillna(0).astype('int64')
#所有 motif 的总数之和=所有 subtype 的 all 总数之和
assert summary['total_instances'].sum() == cells.loc[
    cells['pattern_class'] == 'all', 'total_instances'
].sum()
out.mkdir(parents=True, exist_ok=True)
summary.to_csv(out / 'motif_summary.tsv', sep='\t', index=False)
cells.to_csv(out / 'celltype_summary.tsv', sep='\t', index=False, na_rep='NA')#na_rep="NA" 表示缺失值保存为 NA
long.merge(meta, on='motif_name', validate='many_to_one').to_csv(
    out / 'motif_counts_by_subtype.tsv', sep='\t', index=False) #给各 subtype 的 motif 计数添加分类，再输出明细表
print(f'Done: {len(inputs)} subtypes; output: {out}')
