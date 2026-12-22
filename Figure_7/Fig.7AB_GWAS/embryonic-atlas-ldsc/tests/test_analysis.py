"""Small deterministic regression checks. Real GWAS files are not required."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from atlas_ldsc.common import CELL, GROUP, GROUPS, ID, SE, TAU, P, Q, Z, cells, studies
from atlas_ldsc.fit import align, fit_targets, h2_screen
from atlas_ldsc.model import coefficient
from atlas_ldsc.reference import (
    annotate,
    assign_tertiles,
    load_reference,
    prepare_peaks,
    score_chromosome,
)
from atlas_ldsc.results import complete


class AtlasTests(unittest.TestCase):
    def test_half_open_intervals(self):
        pos = np.array([10, 11, 9, 2, 7, 15])
        intervals = np.array([[2, 10], [7, 11], [7, 9]])
        calls = np.array([[1, 0], [1, 0], [0, 1]], dtype=bool)
        expected = [[1, 0], [0, 0], [1, 0], [1, 0], [1, 1], [0, 0]]
        np.testing.assert_array_equal(annotate(pos, intervals, calls), expected)

    def test_tied_and_missing(self):
        index = pd.Index(["a", "b", "c", "d", "e", "f", "g", "h"])
        scores = np.array([0.2, 0.2, 0.2, 0.2, np.nan, 0.6, 0.8, 0.9])
        assigned = assign_tertiles(index, scores)
        self.assertEqual(assigned[4], -1)
        np.testing.assert_array_equal(np.bincount(assigned[assigned >= 0]), [3, 2, 2])
        np.testing.assert_array_equal(assigned, assign_tertiles(index[::-1], scores[::-1])[::-1])

    def test_alleles_and_order(self):
        ref = {
            "snp": pd.Index(["rs1", "rs2", "rs3", "rs4"]),
            "alleles": np.array([["A", "G"], ["A", "T"], ["T", "G"], ["A", "G"]]),
        }
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test.tsv"
            path.write_text(
                "SNP A1 A2 N Z\nrs3 A C 20 -2\nrs2 A T 22 3\nrs1 G A 21 1\nrs4 T G 22 2\nrs1 G A 3 4\n"
            )
            ix, n, chi = align(path, ref)
            np.testing.assert_array_equal(ix, [0, 2])
            np.testing.assert_array_equal(n, [21, 20])
            np.testing.assert_array_equal(chi, [1, 4])

    def test_bh_family(self):
        import scipy.special

        frame = pd.MultiIndex.from_product(
            [list(studies()), list(cells()), GROUPS], names=[ID, CELL, GROUP]
        ).to_frame(index=False)
        frame[TAU] = 0.0
        frame[SE] = 1.0
        frame.loc[0, TAU] = 5.5
        frame[Z] = frame[TAU]
        frame[P] = scipy.special.ndtr(-frame[Z])
        result = complete(frame)
        self.assertAlmostEqual(result.loc[0, Q], frame.loc[0, P] * 54365)
        self.assertAlmostEqual(result.loc[1, Q], 0.5)
        complete(result, check_table=True)
        # A pooled adjustment across four groups must fail the supplement check.
        pooled = result.copy()
        pooled.loc[0, Q] = frame.loc[0, P] * len(frame)
        with self.assertRaisesRegex(ValueError, "Incorrect BH adjustment"):
            complete(pooled, check_table=True)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            complete(pd.concat([frame.iloc[1:], frame.iloc[[1]]], ignore_index=True))
        with self.assertRaises(ValueError):
            complete(frame.iloc[:-1])


@unittest.skipUnless(
    importlib.util.find_spec("ldscore"),
    "Set PYTHONPATH to the CBIIT/ldsc checkout for reference tests",
)
class LDSCTests(unittest.TestCase):
    def test_agreement_with_ldsc(self):
        from ldscore.regressions import Hsq

        rng = np.random.default_rng(41)
        n = rng.uniform(5e4, 1.1e5, 5000)
        ld = rng.uniform(0.3, 20, (5000, 4))
        wt = rng.uniform(1, 6, 5000)
        chi = rng.chisquare(1, 5000) * (1 + 0.04 * ld[:, 0])
        m = np.array([100000, 500000, 40000, 30000])
        actual = coefficient(chi, n, wt, ld[:, 1:], ld[:, 0], m.sum())
        model = Hsq(
            chi[:, None],
            ld,
            wt[:, None],
            n[:, None],
            m[None, :],
            n_blocks=200,
            intercept=None,
            twostep=None,
            old_weights=True,
        )
        np.testing.assert_allclose(actual[:2], [model.coef[0], model.coef_se[0]], rtol=1e-8)
        ref = dict(baseline=ld, weights=wt, base_m=m)
        qc = h2_screen(ref, np.arange(len(n)), n, chi)
        self.assertAlmostEqual(qc["h2_z"], qc["h2"] / qc["h2_se"])

    def test_plink_to_regression(self):
        """Use tiny synthetic fixtures to exercise the real PLINK reader and 1-cM LD scores."""
        rng = np.random.default_rng(105)
        size = 1200
        subs = ["C1.1", "C2.1", "C3.1"]
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            pl = folder / "plink_files/plink_files"
            base = folder / "baseline_v1.2/baseline_v1.2"
            weights = folder / "weights/weights"
            for d in [pl, base, weights]:
                d.mkdir(parents=True)
            prefix = pl / "1000G.EUR.hg38.1"
            pos = np.arange(size) * 50 + 1
            snps = np.array([f"rs{i}" for i in range(size)])
            frame = pd.DataFrame({"CHR": 1, "SNP": snps, "BP": pos})
            bim = frame.assign(CM=np.arange(size) * 0.012, A1="A", A2="G")
            bim[["CHR", "SNP", "CM", "BP", "A1", "A2"]].to_csv(
                str(prefix) + ".bim", sep="\t", header=False, index=False
            )
            Path(str(prefix) + ".fam").write_text(
                "".join(f"F{i} P{i} 0 0 0 -9\n" for i in range(80))
            )
            codes = rng.choice([0, 2, 3], size=(size, 20, 4))
            packed = (codes @ np.array([1, 4, 16, 64])).astype("u1")
            Path(str(prefix) + ".bed").write_bytes(b"\x6c\x1b\x01" + packed.tobytes())
            frame.assign(baseL2=rng.uniform(1, 8, size)).to_csv(
                base / "baseline.1.l2.ldscore.gz", sep="\t", index=False
            )
            (base / "baseline.1.l2.M_5_50").write_text(str(size))
            frame.assign(L2=rng.uniform(1, 4, size)).to_csv(
                weights / "weights.hm3_noMHC.1.l2.ldscore.gz", sep="\t", index=False
            )
            bp = pos[::2] - 1
            peaks = [f"chr1:{p}-{p + 5}" for p in bp]
            hits = pd.DataFrame(rng.integers(0, 2, (len(bp), len(subs))).astype(bool), columns=subs)
            hits.loc[~hits.any(axis=1), subs[-1]] = True
            hits.insert(0, "Peaks", peaks)
            hits.to_csv(folder / "matrix.csv", index=False)
            annotation = pd.DataFrame(
                {
                    "peak": peaks,
                    "chr": "chr1",
                    "start": bp,
                    "end": bp + 5,
                    "Evolutionary_distance": rng.random(len(bp)),
                }
            )
            annotation.to_csv(folder / "distances.csv", index=False)
            arrays = prepare_peaks(folder / "matrix.csv", folder / "distances.csv", subs, folder)
            score_chromosome(1, *arrays, subs, folder, folder)
            ref = load_reference(folder, subs, [1])
            self.assertEqual(len(ref["snp"]), size)
            n = np.full(size, 150000.0)
            chi = rng.chisquare(1, size)
            for model in ("atlas", "subtype"):
                results = list(fit_targets(ref, np.arange(size), n, chi, subs, model))
                self.assertEqual(len(results), 4 * len(subs))
                self.assertTrue(all(0 <= r[P] <= 1 for r in results))
