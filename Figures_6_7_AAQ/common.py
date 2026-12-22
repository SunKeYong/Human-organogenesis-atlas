"""三组分析共用的路径、亚型顺序和读表方法。"""
import os
import sys
from pathlib import Path

if len(sys.argv) != 2 or sys.argv[1] not in ("GWAS", "HAR", "hCONDEL"):
    raise SystemExit(f"用法：python -B {sys.argv[0]} GWAS 或 HAR 或 hCONDEL")
name = sys.argv[1]

folder = Path(__file__).resolve().parent
inputs = folder / "inputs"
out = folder / "results" / name
out.mkdir(parents=True, exist_ok=True)

os.environ["MPLBACKEND"] = "Agg"
os.environ["MPLCONFIGDIR"] = str(out / ".matplotlib")
os.environ["NUMBA_CACHE_DIR"] = str(out / ".numba")
os.environ["NUMBA_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import pandas as pd


def read_table(path, **kwargs):
    return pd.read_csv(path, sep="\t", keep_default_na=False,
                       float_precision="round_trip", **kwargs)


# 三组使用同一份 131 亚型清单，含每个亚型的 peak 文件、大类和颜色。
cells = read_table(inputs / "peak_reference.tsv")
cells = cells.set_index("celltype", verify_integrity=True)
groups = [f"C{i}" for i in range(1, 12)]
assert len(cells) == 131 and set(cells.major) == set(groups)


# 03 和 04 各自从 02 的字段开始计算，重跑时忽略已经写入的绘图结果。
plot_columns = ["UMAP1", "UMAP2", "leiden", "variant_row", "heatmap_group", "REF_FREQ"]


def read_selected():
    rows = read_table(out / "selected.tsv")
    rows = rows.drop(columns=plot_columns, errors="ignore")
    matrix = read_table(out / "selected_matrix.tsv", index_col="variant_id")
    assert matrix.index.equals(pd.Index(rows.variant_id)), "入选表和矩阵的变异 ID 或行序不一致"
    assert matrix.columns.equals(cells.index), "入选矩阵的亚型列与清单不一致"
    return rows, matrix.to_numpy()


def update_selected(rows):
    # 热图的行序不同，按变异 ID 写回本步的结果，保留另一张图的字段。
    selected = read_table(out / "selected.tsv")
    results = rows.set_index("variant_id", verify_integrity=True)
    for col in plot_columns:
        if col in results:
            selected[col] = results.loc[selected.variant_id, col].to_numpy()
    selected.to_csv(out / "selected.tsv", sep="\t", index=False)
