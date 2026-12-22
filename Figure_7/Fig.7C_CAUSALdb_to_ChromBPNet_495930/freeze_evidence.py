"""Maintainer utility. Project historical external reviews to row-indexed evidence.

The public pipeline consumes these small tables offline. This utility never reads
the final ChromBPNet inputs or VCF. It requires the original
pre-review audit and study evidence archives. It is not a web scraper.
"""
import argparse
from collections import Counter
import gzip
import json
import os
from pathlib import Path

from records import Row, rows, table
from selection import COMP, digest, require


def project(path, header, records):
    # Omit the source filename and timestamp so two exports have the same content.
    with path.open("wb") as out, gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as gz:
        gz.write(("\t".join(header) + "\n").encode())
        for entry in records:
            gz.write(("\t".join(map(str, entry)) + "\n").encode())


def convert(mask, swap):
    if not mask:
        return "."
    choices = {"EA": 0, "NEA": 1}
    return "".join(sorted(str(choices[t] ^ int(swap)) for t in mask.split("|")))


def legacy_evidence(path, groups):
    prior = {}
    ids = {}
    for h in table(path):
        ea, nea = h["ea"], h["nea"]
        if h["strand"] == "-":
            ea, nea = ea.translate(COMP)[::-1], nea.translate(COMP)[::-1]
        key = Row(0, 0, h["chrom19"], int(h["pos19"]), h["strand"], h["chrom"],
                  int(h["pos"]), h["rsid"], ea, nea).key()
        row = groups[key]
        swap = ea != row.ea
        require(row.i not in prior and h["id"] not in ids, "Repeated historical group")
        ids[h["id"]] = row.i
        prior[row.i] = (h["id"].removeprefix("rank_ID_"), h["reason"],
                        convert(h["hg19_supported_REF"], swap),
                        convert(h["hg38_supported_REF"], swap))
    return prior, ids


def registry_evidence(path, by_index, prior):
    data = {}
    for h in table(path):
        i = int(h["row_id"])
        r = by_index[i]
        require((r.chrom, str(r.pos), r.rsid, r.ea, r.nea, r.hc, str(r.hp)) ==
                tuple(h[k] for k in ("chrom", "bp", "rsid", "ea", "nea", "hg19_chr", "hg19_bp")),
                f"Registry order mismatch at group {i}")
        require(i not in data and i not in prior, "Repeated registry entry")
        data[i] = (h["registry_37"], h["registry_38"], h["NCBI_38_if_queried"] or ".")
    return data


def study_evidence(path, ids, by_index):
    counts = Counter()
    for h in table(path):
        if h["result"] != "confirmed":
            continue
        key = h["input_vcf_rank_id"]
        i = ids[key] if ids is not None else int(key.removeprefix("G"))
        row = by_index[i]
        require(h["rsid"] == row.rsid and row.strand == "+" and
                {row.ea, row.nea} == {h["source_EA_hg19"], h["source_NEA_hg19"]},
                f"Study evidence mismatch for group {i}")
        ref, alt = h["published_REF"], h["published_ALT"]
        delta = len(alt) - len(ref)
        require(ref and alt and delta and abs(delta) == abs(len(row.ea) - len(row.nea)),
                f"Unexpected published allele lengths for group {i}")
        require(h["source_build"] in {"19", "38"}, "Unknown study assembly")
        counts[i, h["source_build"], "ins" if delta > 0 else "del", h["proof"]] += 1
    return counts


def previous_names(path):
    """A direction named before its opposite was found kept the bare rank ID."""
    evidence = {}
    for h in table(path):
        if h["result"] == "confirmed":
            rid = h["input_vcf_rank_id"]
            evidence.setdefault(rid, set()).add((h["scoring_event"], h["new_score_id"]))
    return {rid: event for rid, items in evidence.items() if len(items) > 1
            for event, sid in items if sid == rid}


def freeze(args):
    groups = {}
    for r in rows(args.mapped):
        groups.setdefault(r.key(), r)
    by_index = {row.i: row for row in groups.values()}
    prior, ids = legacy_evidence(args.legacy, groups)
    reg = registry_evidence(args.registry, by_index, prior)
    confirmations = study_evidence(args.early_studies, ids, by_index)
    later = study_evidence(args.later_studies, None, by_index)
    require(all(k[0] in reg for k in later), "Unrecognized study group")
    print("Prior groups, new indels, prior and new confirmed study records:",
          len(prior), len(reg), sum(confirmations.values()), sum(later.values()))
    confirmations.update(later)

    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    files = ("legacy.tsv.gz", "registry.tsv.gz", "studies.tsv.gz")
    project(out / files[0], ("group", "rank", "basis", "r19", "r38"),
            ((i, *prior[i]) for i in sorted(prior)))
    project(out / files[1], ("group", "r19", "r38", "ncbi"),
            ((i, *reg[i]) for i in sorted(reg)))
    project(out / files[2], ("group", "build", "event", "proof", "n"),
            ((*key, value) for key, value in sorted(confirmations.items())))
    sources = ("legacy", "registry", "early_studies", "later_studies")
    manifest = {"map_sha256": digest(args.mapped),
                "historical_unsuffixed_ids": previous_names(args.early_studies),
                "archive_sha256": {k: digest(getattr(args, k)) for k in sources},
                "sha256": {k: digest(out / k) for k in files}}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    os.umask(0o022)
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("mapped", "legacy", "registry", "early-studies", "later-studies", "out"):
        parser.add_argument("--" + option, required=True, type=Path)
    freeze(parser.parse_args())
