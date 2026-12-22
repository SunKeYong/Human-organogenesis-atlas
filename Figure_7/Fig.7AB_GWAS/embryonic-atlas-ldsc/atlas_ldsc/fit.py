"""Prepare harmonized study inputs and fit one cell-specific annotation at a time."""

import hashlib

import numpy as np
import pandas as pd

from .common import (
    CELL,
    GROUP,
    GROUPS,
    ID,
    SE,
    TAU,
    P,
    Z,
    cells,
    check,
    studies,
    write_table,
)
from .model import coefficient
from .reference import load_archived_reference, load_reference

SNP_ORDER_SHA256 = "7ff0bbc49cf3989ff7b2cb46c144eb1b45de103edb02305d40617677431c282b"


def archived_input(path, metadata, snp_count):
    """The original arrays have already passed study-specific QC and chi-square filtering."""
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    check(digest == metadata["input_sha256"], f"{path.name}: wrong analysis input checksum")
    with np.load(path, allow_pickle=False) as data:
        indices, n, chi = data["ix"], data["n"], data["chi"]
    check(
        len(indices) == len(n) == len(chi) == int(metadata["regression_snps"]),
        "Unexpected SNP count",
    )
    check(
        indices[0] >= 0 and indices[-1] < snp_count and (np.diff(indices) > 0).all(),
        "Misordered SNP indices",
    )
    check(
        np.isfinite(n).all() and np.isfinite(chi).all() and (n > 0).all() and (chi >= 0).all(),
        "Invalid N or chi-square",
    )
    return indices, n, chi


def allele_key(a, b):
    """Combine an unordered SNP allele pair with its reverse complement."""
    complement = str.maketrans("ACGT", "TGCA")
    return min(
        "".join(sorted((a, b))), "".join(sorted((a.translate(complement), b.translate(complement))))
    )


def align(path, reference):
    """Align by rsID before using Z squared. No effect direction enters the regression."""
    data = pd.read_csv(
        path,
        sep=r"\s+",
        usecols=["SNP", "A1", "A2", "Z", "N"],
        dtype={"SNP": str, "A1": str, "A2": str},
    )
    data = data.dropna().loc[lambda d: np.isfinite(d.Z) & np.isfinite(d.N) & (d.N > 0)]
    data = data.drop_duplicates("SNP", keep="first").set_index("SNP")
    ref = reference["snp"]
    pos = data.index.get_indexer(ref)
    ix = np.flatnonzero(pos >= 0)
    matched = data.iloc[pos[ix]]
    codes = {
        a + b: allele_key(a, b)
        for a in "ACGT"
        for b in "ACGT"
        if a != b and a + b not in ("AT", "TA", "CG", "GC")
    }
    actual = (matched.A1.str.upper() + matched.A2.str.upper()).map(codes)
    alleles = reference["alleles"][ix]
    expected = pd.Series(np.char.add(alleles[:, 0], alleles[:, 1])).map(codes)
    keep = actual.notna().values & (actual.to_numpy() == expected.to_numpy())
    check(keep.any(), f"No usable allele matches in {path.name}")
    return ix[keep], matched.N.to_numpy(float)[keep], matched.Z.to_numpy(float)[keep] ** 2


def h2_screen(reference, indices, n, chi):
    """Univariate LDSC on the aligned data before the cell-specific chi-square filter."""
    from ldscore.regressions import Hsq

    model = Hsq(
        chi[:, None],
        reference["baseline"][indices, :1],
        reference["weights"][indices, None],
        n[:, None],
        np.array([[float(reference["base_m"][0])]]),
        n_blocks=200,
        intercept=None,
        twostep=30,
        old_weights=False,
    )
    h2, se, intercept = [np.asarray(x).item() for x in (model.tot, model.tot_se, model.intercept)]
    check(se > 0 and np.isfinite([h2, se, intercept]).all(), "Invalid univariate LDSC result")
    return {"h2": h2, "h2_se": se, "h2_z": h2 / se, "intercept": intercept}


def fit_targets(reference, indices, n, chi, subtypes, model):
    """Use an atlas background for all peaks. Fit the three tertiles separately."""
    base = reference["baseline"][indices]
    weights = reference["weights"][indices]
    background = np.column_stack([base, reference["union"][indices]])
    del base
    base_m = reference["base_m"].sum()
    for j, sub in enumerate(subtypes):
        back_m = reference["union_m"]
        if model == "subtype":
            background[:, -1] = reference["union"][indices]
        for g, group in enumerate(GROUPS):
            if model == "subtype" and g == 1:
                background[:, -1] = reference["targets"][indices, j]
                back_m = reference["target_m"][j]
            k = g * len(subtypes) + j
            target = reference["targets"][indices, k]
            total_m = base_m + back_m + reference["target_m"][k]
            tau, se, z, p = coefficient(chi, n, weights, background, target, total_m)
            yield {CELL: sub, GROUP: group, TAU: tau, SE: se, Z: z, P: p}


def fit_studies(args):
    registry = studies()
    selected = args.studies or list(registry)
    subtypes = args.cells or list(cells())
    check(
        set(selected) <= registry.keys() and len(set(selected)) == len(selected),
        "Invalid study list",
    )
    check(
        set(subtypes) <= cells().keys() and len(set(subtypes)) == len(subtypes), "Invalid cell list"
    )
    if args.archived_scores:
        ref = load_archived_reference(args.archived_scores, subtypes)
    else:
        ref = load_reference(args.scores, subtypes)
    check(
        ref["baseline"].shape[1] == 53 and len(ref["snp"]) == 1186879,
        "Expected the atlas baseline v1.2 and regression weights",
    )
    order_hash = hashlib.sha256(("\n".join(ref["snp"]) + "\n").encode()).hexdigest()
    check(order_hash == SNP_ORDER_SHA256, "Unexpected reference SNP identifiers or ordering")
    folder = args.out
    if args.cells:
        folder = folder / "subsets" / hashlib.sha256(",".join(subtypes).encode()).hexdigest()[:12]
    for sid in selected:
        if args.aligned:
            indices, n, chi = archived_input(
                args.aligned / f"{sid}.npz", registry[sid], len(ref["snp"])
            )
            screen = {"input": "archived"}
        else:
            indices, n, chi = align(args.sumstats / f"{sid}.sumstats.gz", ref)
            screen = h2_screen(ref, indices, n, chi)
            cutoff = max(80.0, 0.001 * n.max())
            screen.update(input="harmonized", chi_square_cutoff=cutoff)
            mask = chi < cutoff
            indices, n, chi = indices[mask], n[mask], chi[mask]
        check(
            len(indices) >= 600000 and len(np.unique(ref["chrom"][indices])) == 22,
            f"{sid}: insufficient SNPs or incomplete autosomal coverage",
        )
        if args.check_counts:
            check(
                len(indices) == int(registry[sid]["regression_snps"]),
                f"{sid}: SNP count differs from inventory",
            )
        qc = {
            ID: sid,
            **screen,
            "regression_snps": len(indices),
            "min_n": n.min(),
            "max_n": n.max(),
        }
        write_table(pd.DataFrame([qc]), folder / "qc" / f"{sid}.csv")
        if not args.screen_only:
            fits = pd.DataFrame(fit_targets(ref, indices, n, chi, subtypes, args.model))
            fits.insert(0, ID, sid)
            fits["model"] = args.model
            fits["regression_snps"] = len(indices)
            write_table(fits, folder / args.model / f"{sid}.csv")
        print(sid, len(indices), "SNPs", folder, flush=True)
