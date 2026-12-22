"""Cell-specific S-LDSC with a free intercept and delete-one-block standard errors."""

import math

import numpy as np

from .common import check


def coefficient(chi, n, weights, background, target, total_m, blocks=200):
    """Estimate the first coefficient in [target | background | intercept].

    Use the fixed, aggregate-h2 regression weights of LDSC --h2-cts.
    Per-block cross-products keep the size of the temporary design bounded.
    SNPs must already be aligned and in genomic order. total_m sums the common
    SNP counts of all annotations in this particular design, including overlaps.
    """
    count = len(n)
    columns = background.shape[1] + 2
    check(count > max(blocks, columns) and blocks >= 2, "Too few SNPs for block regression")
    check(
        total_m > 0 and len(target) == len(chi) == len(weights) == len(background) == count,
        "Inconsistent input dimensions or M",
    )
    nbar = n.mean()
    ld = background.sum(axis=1) + target
    h2 = np.clip(total_m * (chi.mean() - 1.0) / np.mean(ld * n), 0.0, 1.0)
    variance = 2 * np.square(1 + n * h2 / total_m * np.maximum(ld, 1.0))
    w = np.sqrt((1.0 / variance) / np.maximum(weights, 1.0))
    w /= w.sum()
    edges = np.floor(np.linspace(0, count, blocks + 1)).astype(int)
    xtx = np.empty((blocks, columns, columns))
    xty = np.empty((blocks, columns))
    scratch = np.empty((np.diff(edges).max(), columns))
    for k, (start, stop) in enumerate(zip(edges[:-1], edges[1:])):
        sl = slice(start, stop)
        x = scratch[: stop - start]
        x[:, 0] = target[sl]
        x[:, 1:-1] = background[sl]
        x[:, :-1] *= n[sl, None]
        x[:, :-1] /= nbar
        x[:, -1] = 1.0
        x *= w[sl, None]
        xtx[k] = x.T @ x
        xty[k] = x.T @ (chi[sl] * w[sl])
    xx = xtx.sum(axis=0)
    xy = xty.sum(axis=0)
    estimate = np.linalg.solve(xx, xy)[0]
    deleted = np.linalg.solve(xx - xtx, (xy - xty)[..., None])[:, 0, 0]
    pseudo = blocks * estimate - (blocks - 1) * deleted
    tau = estimate / nbar
    se = pseudo.std(ddof=1) / math.sqrt(blocks) / nbar
    check(np.isfinite(tau) and np.isfinite(se) and se > 0, "Degenerate S-LDSC estimate")
    z = tau / se
    return tau, se, z, 0.5 * math.erfc(z / math.sqrt(2.0))
