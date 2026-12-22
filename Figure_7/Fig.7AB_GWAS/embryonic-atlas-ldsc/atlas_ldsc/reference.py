"""Build binary annotations and EUR LD scores from GRCh38 accessible peaks."""

import numpy as np
import pandas as pd

from .common import atomic, cells, check, write_table

AUTOSOMES = tuple(range(1, 23))
BIN_NAMES = ("low", "middle", "high")


def assign_tertiles(peaks, distances):
    """Order finite distances across the atlas. Break ties by coordinate hash."""
    valid = np.flatnonzero(np.isfinite(distances))
    tie = pd.util.hash_pandas_object(peaks, index=False).to_numpy()
    check(len(np.unique(tie)) == len(peaks), "Ambiguous coordinate hash")
    order = valid[np.lexsort((tie[valid], distances[valid]))]
    group = np.full(len(peaks), -1, dtype=np.int8)
    for i, indices in enumerate(np.array_split(order, 3)):
        group[indices] = i
    return group


def prepare_peaks(matrix, annotation, subtypes, output):
    calls = pd.read_csv(matrix, usecols=["Peaks", *subtypes], dtype={c: bool for c in subtypes})
    calls = calls.set_index("Peaks", verify_integrity=True)[subtypes]
    coordinates = (
        calls.index.to_series()
        .str.extract(r"^chr([1-9]|1[0-9]|2[0-2]):(\d+)-(\d+)$")
        .dropna()
        .astype("int64")
    )
    calls = calls.loc[coordinates.index]
    check(
        len(calls) > 0 and calls.notna().all().all() and calls.any(axis=1).all(),
        "Invalid autosomal peak matrix",
    )
    check((coordinates[2] > coordinates[1]).all(), "Invalid half-open peak interval")
    coord_name = pd.read_csv(annotation, nrows=0).columns[0]
    meta = pd.read_csv(
        annotation, usecols=[coord_name, "chr", "start", "end", "Evolutionary_distance"]
    )
    meta = meta.set_index(coord_name, verify_integrity=True)
    keys = meta.chr + ":" + meta.start.astype(str) + "-" + meta.end.astype(str)
    check((keys == meta.index).all(), "Inconsistent coordinates in peak annotation")
    distance = meta["Evolutionary_distance"].reindex(calls.index).to_numpy(dtype=float)
    bins = assign_tertiles(calls.index, distance)
    membership = pd.DataFrame(
        {
            "peak": calls.index,
            "Evolutionary_distance": distance,
            "bin": np.array(["missing", *BIN_NAMES])[bins + 1],
        }
    )
    write_table(membership, output / "peak_membership.tsv.gz", "\t")
    counts = pd.DataFrame(
        {
            "subtype": subtypes,
            "all": calls.sum(axis=0).values,
            **{name: calls.iloc[bins == i].sum(axis=0).values for i, name in enumerate(BIN_NAMES)},
            "missing_distance": calls.iloc[bins < 0].sum(axis=0).values,
        }
    )
    write_table(counts, output / "subtype_peak_counts.tsv", "\t")
    return coordinates.to_numpy(), calls.to_numpy(dtype=bool), bins


def annotate(positions, intervals, calls):
    """SNP membership in a union of overlapping half-open intervals, in BIM order."""
    order = np.argsort(positions, kind="stable")
    sorted_pos = positions[order]
    lo, hi = np.searchsorted(sorted_pos, intervals).T
    result = np.empty((len(positions), calls.shape[1]), dtype=np.uint8)
    for j, take in enumerate(calls.T):
        changes = np.bincount(lo[take], minlength=len(order) + 1) - np.bincount(
            hi[take], minlength=len(order) + 1
        )
        result[order, j] = np.cumsum(changes[:-1]) > 0
    return result


def score_chromosome(chrom, coords, calls, bins, subtypes, refs, output):
    from ldscore import ldscore as ld
    from ldscore import parse

    prefix = str(refs / f"plink_files/plink_files/1000G.EUR.hg38.{chrom}")
    base = refs / f"baseline_v1.2/baseline_v1.2/baseline.{chrom}.l2"
    weights = refs / f"weights/weights/weights.hm3_noMHC.{chrom}.l2.ldscore.gz"
    bim = parse.PlinkBIMFile(prefix + ".bim")
    n = parse.PlinkFAMFile(prefix + ".fam").n
    keep = coords[:, 0] == chrom
    intervals = coords[keep, 1:]
    membership = calls[keep]
    group = bins[keep]
    check(len(intervals) > 0, f"No peaks on chromosome {chrom}")
    g = ld.PlinkBEDFile(prefix + ".bed", n, bim)
    variants = bim.df.iloc[g.kept_snps].reset_index(drop=True)
    positions = variants.BP.to_numpy(dtype=np.int64) - 1
    check(
        variants.CHR.eq(chrom).all() and variants.SNP.is_unique, "Check chromosome and rsIDs in BIM"
    )
    full = annotate(positions, intervals, membership)
    union = full.max(axis=1, keepdims=True)
    subsets = [annotate(positions, intervals[group == i], membership[group == i]) for i in range(3)]
    annotations = np.column_stack([union, full, *subsets])
    counts = annotations[g.maf > 0.05].sum(axis=0, dtype=np.int64)
    left = ld.getBlockLefts(variants.CM.to_numpy(), 1.0)
    check(left[-1] > 0, "A 1-cM window covers the entire chromosome. Check the genetic map.")
    scores = g.ldScoreVarBlocks(left, 50, annot=np.ascontiguousarray(annotations, dtype=float))
    baseline = pd.read_csv(str(base) + ".ldscore.gz", sep=r"\s+")
    weight = pd.read_csv(weights, sep=r"\s+").set_index("SNP", verify_integrity=True)
    terms = [col for col in baseline if col not in ("CHR", "BP", "SNP", "CM", "MAF")]
    m = np.loadtxt(str(base) + ".M_5_50", ndmin=1)
    check(
        len(m) == len(terms) and terms[0] == "baseL2",
        "Mismatch in baseline annotations or M counts",
    )
    check(baseline.SNP.is_unique and baseline.CHR.eq(chrom).all(), "Invalid baseline SNPs")
    use = baseline[baseline.SNP.isin(weight.index)].sort_values("BP", kind="stable")
    idx = pd.Index(variants.SNP).get_indexer(use.SNP)
    check(len(idx) > 0 and (idx >= 0).all(), "Reference panel is missing regression SNPs")
    aligned = variants.iloc[idx]
    ww = weight.loc[use.SNP]
    check(
        np.array_equal(use.BP.values, aligned.BP.values)
        and np.array_equal(ww.BP.values, use.BP.values),
        "Baseline, weights and BIM must be on the same build",
    )
    with atomic(output / f"chr{chrom}.npz") as tmp:
        np.savez(
            tmp,
            snp=use.SNP.to_numpy(dtype="U"),
            alleles=aligned[["A1", "A2"]].to_numpy(dtype="U"),
            baseline=use[terms].to_numpy(dtype=float),
            weights=ww.L2.to_numpy(dtype=float),
            names=np.array(terms),
            base_m=m,
            cells=np.array(subtypes),
            m=counts,
            scores=np.round(scores[idx], 3),
        )


def build_reference(args):
    subtypes = list(cells())
    peaks = prepare_peaks(args.matrix, args.annotation, subtypes, args.out)
    for c in args.chromosomes:
        check(c in AUTOSOMES, "Only chromosomes 1–22 are supported")
        score_chromosome(c, *peaks, subtypes, args.refs, args.out)
        print(f"Completed chromosome {c}", flush=True)


def load_reference(directory, subtypes, chromosomes=AUTOSOMES):
    """Keep all four target columns per requested subtype, plus the full atlas union."""
    blocks = []
    all_ids = []
    all_alleles = []
    all_weights = []
    all_chr = []
    base_m = counts = None
    for c in chromosomes:
        with np.load(directory / f"chr{c}.npz", allow_pickle=False) as part:
            labels = part["cells"].tolist()
            if base_m is None:
                names = part["names"]
                reference_labels = labels
                base_m = np.zeros_like(part["base_m"])
                indices = [
                    1 + g * len(labels) + labels.index(cell) for g in range(4) for cell in subtypes
                ]
                selected = [0, *indices]
                counts = np.zeros(len(selected), dtype=np.int64)
            check(
                labels == reference_labels and np.array_equal(part["names"], names),
                "Inconsistent chromosome annotations",
            )
            snps = part["snp"]
            scores = part["scores"][:, selected]
            blocks.append(np.column_stack([part["baseline"], scores]))
            all_ids.append(snps)
            all_chr.append(np.full(len(snps), c))
            all_alleles.append(part["alleles"])
            all_weights.append(part["weights"])
            base_m += part["base_m"]
            counts += part["m"][selected]
    design = np.vstack(blocks)
    del blocks
    n_base = len(base_m)
    snps = pd.Index(np.concatenate(all_ids))
    weights = np.concatenate(all_weights)
    check(
        snps.is_unique and np.isfinite(weights).all() and np.isfinite(design).all(),
        "Invalid reference rows",
    )
    check((counts > 0).all(), "An annotation has no common SNPs")
    return dict(
        snp=snps,
        chrom=np.concatenate(all_chr),
        alleles=np.vstack(all_alleles),
        weights=weights,
        baseline=design[:, :n_base],
        base_m=base_m,
        union=design[:, n_base],
        union_m=counts[0],
        targets=design[:, n_base + 1 :],
        target_m=counts[1:],
    )


def load_archived_reference(directory, subtypes):
    """Read the split caches used for the original all-peak and tertile regressions."""
    with np.load(directory / "background.npz", allow_pickle=False) as source:
        ids = pd.Index(source["snps"])
        design = source["ld"]
        counts = source["m"]
        ref = dict(
            snp=ids,
            weights=source["w"],
            chrom=source["chrom"],
            baseline=design[:, :-1],
            union=design[:, -1],
            base_m=counts[:-1],
            union_m=counts[-1],
        )
    targets = np.empty((len(ids), 4 * len(subtypes)), dtype=float, order="F")
    m = np.zeros(targets.shape[1], dtype=np.int64)
    for folder, offset, n_groups in [("all", 0, 1), ("bins", len(subtypes), 3)]:
        seen = np.zeros(len(ids), dtype=bool)
        for chrom in AUTOSOMES:
            with np.load(directory / folder / f"cell.{chrom}.npz", allow_pickle=False) as part:
                labels = part["cells"].tolist()
                if folder == "bins":
                    check(
                        tuple(part["groups"]) == BIN_NAMES,
                        "Unexpected order of conservation groups",
                    )
                else:
                    check(labels.pop() == "all_subtypes", "The union must be the final column")
                check(len(labels) == len(set(labels)) == 131, "Unexpected archived subtypes")
                idx = ids.get_indexer(part["snp"])
                keep = idx >= 0
                ix = idx[keep]
                check(
                    len(np.unique(ix)) == len(ix) and not seen[ix].any(),
                    "Duplicate archived reference SNP",
                )
                seen[ix] = True
                cols = [
                    g * len(labels) + labels.index(cell)
                    for g in range(n_groups)
                    for cell in subtypes
                ]
                block = slice(offset, offset + len(cols))
                values = part["ld"]
                if folder == "all":
                    check(
                        np.array_equal(values[keep, -1], ref["union"][ix]),
                        "Inconsistent atlas background",
                    )
                targets[ix, block] = values[np.ix_(keep, cols)]
                m[block] += part["M5"][cols]
        check(seen.all(), "Incomplete archived SNP coverage")
    check((m > 0).all() and np.isfinite(targets).all(), "Invalid archived LD scores")
    ref.update(targets=targets, target_m=m)
    return ref
