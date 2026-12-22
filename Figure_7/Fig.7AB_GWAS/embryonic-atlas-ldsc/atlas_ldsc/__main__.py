"""Command line for the embryonic chromatin atlas analyses."""

import os
from argparse import ArgumentParser
from pathlib import Path

from .fit import fit_studies
from .reference import AUTOSOMES, build_reference
from .results import run


def main():
    os.umask(0o022)
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="step", required=True)
    ref = commands.add_parser("reference", help="Compute 1-cM annotation LD scores by chromosome")
    ref.add_argument("--matrix", type=Path, required=True, help="Peak by subtype CSV")
    ref.add_argument("--annotation", type=Path, required=True, help="Peak metadata CSV")
    ref.add_argument(
        "--refs", type=Path, required=True, help="Root of extracted reference archives"
    )
    ref.add_argument("--chromosomes", type=int, nargs="+", default=AUTOSOMES)
    ref.set_defaults(action=build_reference)
    fit = commands.add_parser("fit", help="Screen and fit harmonized GWAS")
    references = fit.add_mutually_exclusive_group(required=True)
    references.add_argument(
        "--scores", type=Path, help="Directory produced by the reference command"
    )
    references.add_argument(
        "--archived-scores", type=Path, help="Original background.npz, all/ and bins/ LD scores"
    )
    inputs = fit.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--sumstats", type=Path, help="Directory with GWAS-###.sumstats.gz files")
    inputs.add_argument(
        "--aligned", type=Path, help="Directory with checksummed GWAS-###.npz analysis inputs"
    )
    fit.add_argument("--studies", nargs="+", help="Subset of Supplement IDs, e.g. GWAS-095")
    fit.add_argument("--cells", nargs="+", help="Subset of atlas subtypes, e.g. C6.2")
    fit.add_argument("--screen-only", action="store_true")
    fit.add_argument(
        "--check-counts", action="store_true", help="Require the SNP counts in the study manifest"
    )
    fit.set_defaults(action=fit_studies)
    report = commands.add_parser("report", help="Verify the supplement or combine completed fits")
    source = report.add_mutually_exclusive_group(required=True)
    source.add_argument("--table", type=Path, help="Full four-group atlas supplement CSV")
    source.add_argument(
        "--fits",
        type=Path,
        help="Parent directory containing atlas/ or subtype/ regression results",
    )
    report.add_argument("--figures", action="store_true", help="Draw the manuscript panels")
    report.set_defaults(action=run)
    for cmd in (fit, report):
        cmd.add_argument("--model", choices=["atlas", "subtype"], default="atlas")
    for cmd in (ref, fit, report):
        cmd.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.step == "fit" and args.archived_scores and not args.aligned:
        parser.error(
            "--archived-scores requires --aligned because the archive lacks reference alleles"
        )
    if args.step == "fit" and args.screen_only and args.aligned:
        parser.error("Use harmonized --sumstats for univariate screening before outlier removal")
    if args.step == "report" and args.model == "subtype" and (args.table or args.figures):
        parser.error("Use --model subtype with --fits and without --figures")
    args.action(args)


if __name__ == "__main__":
    main()
