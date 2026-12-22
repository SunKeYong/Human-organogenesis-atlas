"""Gaussian KDE on all estimates with shared bandwidth and a cropped display."""

import math

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

from ..common import (
    CELL,
    GROUP,
    GROUPS,
    ID,
    Z,
    write_table,
)


def draw(frame, out):
    values = frame.pivot(index=[ID, CELL], columns=GROUP, values=Z)[list(GROUPS)].to_numpy()
    medians = np.median(values, axis=0)
    labels = ["All peaks", "Low conservation", "Intermediate conservation", "High conservation"]
    colors = ["#606D7C", "#417799", "#6D8779", "#BC6850"]
    styles = [(0, (4.5, 2.3)), "-", "-", "-"]
    bandwidth = 0.20
    grid = np.linspace(-9, 11.2, 2021)
    curves = []
    for i in range(len(GROUPS)):
        v = np.sort(values[:, i])
        # Gaussian contributions beyond nine bandwidths are below machine precision in the density.
        bounds_left = np.searchsorted(v, grid - 9 * bandwidth)
        bounds_right = np.searchsorted(v, grid + 9 * bandwidth, side="right")
        curve = np.array(
            [
                np.exp(-0.5 * ((v[a:b] - x) / bandwidth) ** 2).sum()
                for x, a, b in zip(grid, bounds_left, bounds_right)
            ]
        ) / (len(v) * bandwidth * math.sqrt(2 * math.pi))
        assert np.isclose(np.trapezoid(curve, grid), 1, rtol=0, atol=1.0e-9)
        assert max(curve) < 0.35
        curves.append(curve)
    W = 183 * 72 / 25.4
    H = 307
    fig = plt.figure(figsize=(W / 72, H / 72), facecolor="white")
    ink = "#1D2B32"
    muted = "#50616A"

    def text(x, y, s, sz=8, **opts):
        return fig.text(
            x / W,
            1 - y / H,
            s,
            ha=opts.pop("ha", "left"),
            va="center",
            fontsize=sz,
            color=opts.pop("color", ink),
            **opts,
        )

    text(9, 14, "S-LDSC coefficient Z distributions", 15, weight="bold")
    text(
        9,
        31,
        "415 GWAS × 131 embryonic cell subtypes  ·  54,365 estimates per peak group",
        8.6,
        color=muted,
    )
    left, right, top, bottom = 50, W - 12, 55, 254
    ax = fig.add_axes([left / W, 1 - bottom / H, (right - left) / W, (bottom - top) / H])
    ax.set_xlim(-6, 6)
    ax.set_ylim(0, 0.352)
    ax.set_xticks(np.arange(-6, 7, 2))
    ax.set_yticks(np.arange(0, 0.351, 0.05))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.tick_params(axis="both", length=2.8, pad=4, width=0.5, colors=muted, labelsize=7.5)
    ax.grid(axis="y", color="#E1E6E8", lw=0.4)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    for s in ["left", "bottom"]:
        ax.spines[s].set_color("#8D9BA1")
        ax.spines[s].set_linewidth(0.5)
    ax.axvline(0, color="#7A888F", lw=0.8, ls=(0, (1.8, 2.6)), zorder=1)
    shown = (grid >= -6) & (grid <= 6)
    write_table(pd.DataFrame({"Z": grid, **dict(zip(GROUPS, curves))}), out / "density_source.csv")
    for i in (1, 2, 3, 0):
        ax.plot(
            grid[shown],
            curves[i][shown],
            color=colors[i],
            lw=1.85,
            linestyle=styles[i],
            zorder=3,
            solid_capstyle="round",
        )
    ax.set_xlabel("S-LDSC coefficient Z", labelpad=6, fontsize=9.2, color=ink, weight="bold")
    ax.set_ylabel("Probability density", labelpad=6, fontsize=9.2, color=ink, weight="bold")
    lx = 325 if plt.rcParams["font.family"][0] == "DejaVu Sans" else 358
    rx = W - 17
    text(lx, 65, "Peak group", 8.2, weight="bold")
    text(rx, 65, "Median Z", 8.2, weight="bold", ha="right")
    for i, (label, color) in enumerate(zip(labels, colors)):
        y = 80 + 14 * i
        fig.add_artist(
            Line2D(
                [lx / W, (lx + 16) / W],
                [1 - y / H] * 2,
                transform=fig.transFigure,
                lw=1.85,
                color=color,
                ls=styles[i],
            )
        )
        text(lx + 21, y, label, 8.0)
        text(rx, y, f"{medians[i]:+.2f}".replace("-", "−"), 8.0, ha="right")
    text(
        9,
        299,
        "Gaussian kernel density estimates, common bandwidth = 0.20 Z units.",
        7.6,
        color=muted,
    )
    stem = "density"
    fig.savefig(
        out / (stem + ".pdf"),
        dpi=400,
        metadata={
            "Title": "S-LDSC coefficient Z distributions",
            "Subject": "Four peak groups with a common Gaussian kernel bandwidth of 0.20 Z units",
        },
    )

    fig.savefig(out / (stem + ".svg"), dpi=400)
    plt.close(fig)
