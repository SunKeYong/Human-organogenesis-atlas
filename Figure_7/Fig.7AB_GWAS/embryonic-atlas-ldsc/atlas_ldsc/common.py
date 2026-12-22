"""Shared data contracts and atomic output helpers."""

import csv
import json
import os
from contextlib import contextmanager
from pathlib import Path
from uuid import uuid4

import pandas as pd

CONFIG = Path(__file__).resolve().parents[1] / "config"
GROUPS = (
    "All peaks",
    "Low sequence conservation",
    "Intermediate sequence conservation",
    "High sequence conservation",
)
ID = "Supplement ID"
OLD = "Original ID"
CELL = "Cell subtype ID"
GROUP = "Peak group"
TAU = "S-LDSC coefficient (tau)"
SE = "Standard error of tau"
Z = "S-LDSC coefficient Z score"
P = "One-sided P value"
Q = "BH-adjusted q value"
COLUMNS = [
    ID,
    OLD,
    "Phenotype group",
    "Analyzed phenotype",
    "Research domain",
    CELL,
    "Cell subtype",
    GROUP,
    Z,
    P,
    Q,
    TAU,
    SE,
]
KEYS = [ID, CELL, GROUP]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_config(filename):
    with (CONFIG / filename).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def studies():
    rows = read_config("studies.tsv")
    index = {r["supplement_id"]: r for r in rows}
    check(
        len(index) == len(rows) == 415 and len({r["study_id"] for r in rows}) == 415,
        "Study identifiers must be unique",
    )
    return index


def cells():
    table = read_config("subtype.color.txt")
    result = {}
    for r in table:
        key, label = r["Subtype_ID_Num_type"].split(":", 1)
        check(key == r["Subtype_ID_Num"] and key not in result, "Invalid or repeated atlas ID")
        result[key] = label
    check(len(result) == 131, "Expected 131 atlas subtypes")
    return result


def panels():
    return json.loads((CONFIG / "panels.json").read_text())


@contextmanager
def atomic(path):
    """Publish a complete file in a single rename, including on a shared filesystem."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{uuid4().hex}.{path.name}")
    try:
        yield tmp
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def write_table(frame, path, sep=","):
    with atomic(path) as tmp:
        frame.to_csv(tmp, index=False, sep=sep)


def read_table(path):
    return pd.read_csv(path, float_precision="round_trip", keep_default_na=False)
