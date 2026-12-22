"""Optional comparison for maintainers with access to the archived release."""
import argparse
from itertools import zip_longest
import json
import os
from pathlib import Path

from assemble import RAW, STRICT
from records import table
from selection import digest, require


def compare(out, archive):
    matched = {}
    for name in (RAW, STRICT):
        original = archive / name
        current = out / name
        require(digest(original) == digest(current), f"File checksum mismatch for {name}")
        with current.open("rb") as fh, original.open("rb") as old:
            n = 0
            for n, (x, y) in enumerate(zip_longest(fh, old), 1):
                require(x == y, f"Mismatch at {name}, line {n}")
        matched[name] = n
    current = table(out / "source_to_model.tsv.gz")
    original = table(archive / "variant_map.tsv.gz")
    n = 0
    for n, (r, h) in enumerate(zip_longest(current, original), 1):
        require(r is not None and h is not None and r["row"] == h["row_id"] == str(n),
                f"Row order changed at {n}")
        require(r["scope"] == h["scope"], f"Assignment scope mismatch at {n}")
        for k, ref in (("standard_ids", "score_id"), ("strict_ids", "no_dash_score_id")):
            require(sorted(r[k].split("|")) == sorted(h[ref].split("|")),
                    f"Variant IDs differ in {k} at {n}")
    matched["mapped_rows_and_scopes"] = n
    return matched


if __name__ == "__main__":
    os.umask(0o022)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.out, args.archive), indent=2))
