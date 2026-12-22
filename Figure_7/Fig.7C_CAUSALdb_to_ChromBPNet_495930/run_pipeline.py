#!/usr/bin/env python3
"""Reproduce the 495,930-row CAUSALdb V2.1 ChromBPNet input snapshot offline."""
import argparse
import json
import os
from pathlib import Path
import platform
import shutil
import sys
from tempfile import TemporaryDirectory

from assemble import assemble, STRICT
from selection import select, lift_positions, require, digest

HERE = Path(__file__).resolve().parent


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--credible-set", type=Path, required=True, help="Original TSV or TSV.gz")
    parser.add_argument("--lift-over", default="liftOver", help="UCSC liftOver executable")
    parser.add_argument("--chain", type=Path, required=True, help="hg19ToHg38.over.chain.gz")
    parser.add_argument("--hg19", type=Path, required=True, help="UCSC hg19 .2bit or indexed FASTA")
    parser.add_argument("--hg38", type=Path, required=True, help="UCSC hg38 .2bit or indexed FASTA")
    parser.add_argument("--fasta", type=Path, required=True, help="Model hg38 FASTA")
    parser.add_argument("--fai", type=Path, help="Model FASTA index if stored separately")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    return parser.parse_args()


def check(actual, expected):
    differences = {k: (actual.get(k), value) for k, value in expected.items()
                   if actual.get(k) != value}
    require(not differences, f"Snapshot validation failed (observed, expected): {differences}")


def run(args):
    import Bio
    import pysam

    require(not args.out.exists(), "Use a fresh output path to preserve existing files")
    tool = shutil.which(args.lift_over)
    require(tool, "UCSC liftOver was not found. Supply --lift-over /path/to/liftOver")
    evidence = HERE / "evidence"
    for path in (args.credible_set, args.chain, args.hg19, args.hg38, args.fasta,
                 args.fai or Path(str(args.fasta) + ".fai"), evidence / "manifest.json"):
        require(path.is_file(), f"Missing input {path}")
    expected = json.loads((HERE / "expected.json").read_text())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".causaldb-", dir=args.out.parent) as tmp:
        stage = Path(tmp)
        stage.chmod(0o755)
        work = stage / "results"
        work.mkdir()
        print("1/3  Filtering CAUSALdb SuSiE PIP > 0.05", flush=True)
        qc = select(args.credible_set, work)
        check(qc, {"hg19_sha256": expected["hg19_sha256"]})
        print(f"2/3  Lifting {qc['hg19_unique']:,} unique ordered records", flush=True)
        qc.update(lift_positions(work, tool, args.chain))
        check(qc, {k: expected[k] for k in ("hg38_sha256", "map_sha256")})
        print(f"3/3  Resolving {qc['mapped']:,} mapped rows and checking both windows", flush=True)
        qc.update(assemble(work, evidence, args.hg19, args.hg38, args.fasta, args.fai))
        check(qc, expected)
        qc["versions"] = dict(python=platform.python_version(), biopython=Bio.__version__,
                              pysam=pysam.__version__)
        qc["inputs"] = {name: digest(file) for name, file in (
            ("chain", args.chain), ("liftOver", tool), ("hg19", args.hg19),
            ("hg38", args.hg38), ("model", args.fasta), ("evidence", evidence / "manifest.json"))}
        qc["validated"] = True
        (work / "QC.json").write_text(json.dumps(qc, indent=2, sort_keys=True) + "\n")
        require(not args.out.exists(), "Output path changed during the run")
        work.rename(args.out)
    print(f"PASS  {qc['strict']:,} comparisons  {args.out / STRICT}")
    print("SHA-256", qc["strict_sha256"])


if __name__ == "__main__":
    os.umask(0o022)
    if sys.version_info < (3, 11):
        raise SystemExit("Use Python 3.11 or newer")
    run(parse_args())
