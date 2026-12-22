"""Assemble complete study-by-subtype grids, adjust p-values and summarize Z."""

import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import false_discovery_control

from .common import (
    CELL,
    COLUMNS,
    GROUP,
    GROUPS,
    ID,
    KEYS,
    OLD,
    SE,
    TAU,
    P,
    Q,
    Z,
    cells,
    check,
    read_table,
    studies,
    write_table,
)

TABLE = "Supplementary_Table_S_LDSC_by_Peak_Conservation.csv"


def combine(fits, model):
    sources = []
    for sid in studies():
        data = read_table(fits / model / f"{sid}.csv")
        check(
            data[ID].eq(sid).all() and data.model.eq(model).all(),
            f"Inconsistent fit file for {sid}",
        )
        sources.append(data)
    return pd.concat(sources, ignore_index=True)


def complete(data, check_table=False):
    registry = studies()
    atlas = cells()
    index = pd.MultiIndex.from_product([list(registry), list(atlas), GROUPS], names=KEYS)
    check(
        len(data) == len(index) and not data.duplicated(KEYS).any(),
        "Missing or duplicate regression results",
    )
    data = data.set_index(KEYS)
    check(index.isin(data.index).all(), "Study, cell or peak-group mismatch")
    data = data.reindex(index).reset_index()
    annotations = {
        OLD: "study_id",
        "Phenotype group": "phenotype_group",
        "Analyzed phenotype": "phenotype",
        "Research domain": "domain",
    }
    labels = {
        column: data[ID].map({sid: s[field] for sid, s in registry.items()})
        for column, field in annotations.items()
    }
    labels["Cell subtype"] = data[CELL].map(atlas)
    for field, values in labels.items():
        if check_table:
            check((data[field] == values).all(), f"Unexpected {field} for the study or subtype ID")
        data[field] = values
    check(
        np.isfinite(data[[TAU, SE, Z, P]].to_numpy(float)).all() and (data[SE] > 0).all(),
        "Invalid estimate or standard error",
    )
    check(
        np.allclose(data[Z], data[TAU] / data[SE], rtol=1e-10, atol=1e-12),
        "Coefficient and Z disagree",
    )
    check(
        np.allclose(data[P], ndtr(-data[Z].to_numpy()), rtol=2e-10, atol=1e-45),
        "Expected a positive, one-sided test",
    )
    for group in GROUPS:
        rows = data[GROUP] == group
        adjusted = false_discovery_control(data.loc[rows, P].values, method="bh")
        if check_table:
            check(
                np.allclose(data.loc[rows, Q], adjusted, rtol=1e-12, atol=1e-45),
                f"Incorrect BH adjustment for {group}",
            )
        else:
            data.loc[rows, Q] = adjusted
    return data[COLUMNS]


def distribution(frame):
    z = frame[Z]
    stats = z.quantile([0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1]).values
    names = ["Minimum", "P01", "P05", "Q1", "Median", "Q3", "P95", "P99", "Maximum"]
    return {
        "N": len(z),
        "Mean": z.mean(),
        "SD": z.std(ddof=1),
        **dict(zip(names, stats)),
        "N below zero": int((z < 0).sum()),
        "N equal to zero": int((z == 0).sum()),
        "N above zero": int((z > 0).sum()),
        "Percent above zero": 100 * (z > 0).mean(),
    }


def summarize(frame, out):
    counts = []
    for group in GROUPS:
        group_data = frame[frame[GROUP] == group]
        counts.append(
            {
                GROUP: group,
                "N": len(group_data),
                **{
                    f"q < {t:g}": int((group_data[Q] < t).sum())
                    for t in (0.05, 0.01, 0.001, 0.0001, 0.00001)
                },
            }
        )
    write_table(pd.DataFrame(counts), out / "Significant_pairs.csv")
    for suffix, columns in [
        ("overall", [GROUP]),
        ("by_GWAS", [ID, OLD, "Analyzed phenotype", "Research domain", GROUP]),
        ("by_cell_subtype", [CELL, "Cell subtype", GROUP]),
    ]:
        records = []
        for key, part in frame.groupby(columns, sort=False):
            values = key if isinstance(key, tuple) else (key,)
            records.append({**dict(zip(columns, values)), **distribution(part)})
        write_table(pd.DataFrame(records), out / f"Distribution_{suffix}.csv")
    wide = frame.pivot(
        index=[ID, OLD, "Analyzed phenotype", "Research domain", CELL, "Cell subtype"],
        columns=GROUP,
        values=Z,
    )
    write_table(
        wide[list(GROUPS)].add_suffix(" | coefficient Z").reset_index(),
        out / "Coefficient_Z_by_GWAS_and_Subtype.csv",
    )
    print(pd.DataFrame(counts).to_string(index=False))


def run(args):
    if args.table:
        data = complete(read_table(args.table), check_table=True)
    else:
        data = complete(combine(args.fits, args.model))
        target = args.out / (TABLE if args.model == "atlas" else "Subtype_background_S_LDSC.csv")
        write_table(data, target)
    summarize(data, args.out)
    if args.figures:
        check(args.model == "atlas", "The manuscript panels use the atlas background")
        from .figures import render

        render(data, args.out)
