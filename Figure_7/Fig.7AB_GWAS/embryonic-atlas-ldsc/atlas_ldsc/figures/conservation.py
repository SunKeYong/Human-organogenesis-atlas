"""Four groups with a frozen clustering tree and per-group BH symbols."""

import matplotlib as mpl
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MplPath

from ..common import (
    CELL,
    CONFIG,
    GROUP,
    GROUPS,
    ID,
    Q,
    check,
    panels,
    read_config,
    write_table,
)
from . import check_alignment


def draw(frame, out):
    layout = panels()["conservation"]
    cols = layout["subtype_order"]
    studies = layout["study_order"]
    subset = frame[frame[ID].isin(studies) & frame[CELL].isin(cols)].copy()
    subset["Designated subtype"] = np.where(
        subset[ID].map(layout["assigned"]) == subset[CELL], "Yes", "No"
    )
    subset["Figure label"] = subset[ID].map(layout["labels"])
    subset["BH family size"] = len(frame) // len(GROUPS)
    q = subset[Q]
    subset["Number of significance stars"] = np.sum(
        q.to_numpy()[:, None] < np.array([1e-3, 1e-4, 1e-5]), axis=1
    )
    subset["Significance mark"] = np.select(
        [q < 1e-5, q < 1e-4, q < 1e-3, q < 0.05], ["***", "**", "*", "dot"], default=""
    )
    for field, order, col in [
        (GROUP, GROUPS, "Peak group order"),
        (ID, studies, "Trait order"),
        (CELL, cols, "Subtype order"),
    ]:
        subset[col] = subset[field].map({v: i + 1 for i, v in enumerate(order)})
    subset = subset.sort_values(["Peak group order", "Trait order", "Subtype order"])
    check(len(subset) == 968, "Incomplete conservation heatmap")
    write_table(subset, out / "conservation_source.csv")
    data = {
        (int(r["Peak group order"]) - 1, int(r["Trait order"]) - 1, int(r["Subtype order"]) - 1): r
        for r in subset.to_dict("records")
    }
    names = [data[0, 0, c]["Cell subtype"] for c in range(11)]
    groups = ["All peaks", "Low", "Intermediate", "High"]
    stem = "conservation"
    palette_rows = read_config("subtype.color.txt")
    palette = {item["Subtype_ID_Num"]: item for item in palette_rows}
    assert len(palette) == len(palette_rows) == 131
    for code, name in zip(cols, names):
        assert palette[code]["Subtype_ID_Num_type"] == code + ":" + name
    color = [palette[code]["Major_ID_color"] for code in cols]
    cmap = mpl.colormaps["RdBu_r"]
    norm = Normalize(-8, 8)
    tree = np.loadtxt(CONFIG / "conservation_tree.tsv", skiprows=1)
    mm = 72 / 25.4
    W = 369
    H = 266
    L = 21
    T = 39
    mw = 74 * mm
    mh = 40 * mm
    gap = 2.7
    panel = (mw - 3 * gap) / 4
    cw = panel / 11
    rh = mh / 22
    bottom = T + mh
    fig = plt.figure(figsize=(W / 72, H / 72), facecolor="white")
    ink = "#1B282F"
    muted = "#475861"

    def text(x, y, s, size, **kw):
        return fig.text(
            x / W,
            1 - y / H,
            s,
            ha=kw.pop("ha", "left"),
            va=kw.pop("va", "center"),
            color=kw.pop("color", ink),
            fontsize=size,
            **kw,
        )

    def line(x, y, xx, yy, col, lw):
        fig.add_artist(
            Line2D(
                [x / W, xx / W],
                [1 - y / H, 1 - yy / H],
                transform=fig.transFigure,
                color=col,
                linewidth=lw,
                solid_capstyle="butt",
            )
        )

    def rect(x, y, ww, hh, col):
        fig.add_artist(
            Rectangle(
                (x / W, 1 - (y + hh) / H),
                ww / W,
                hh / H,
                transform=fig.transFigure,
                facecolor=col,
                edgecolor="none",
                lw=0,
            )
        )

    def ring(x, y, width, height, dx, dy):
        # Outer edge is the exact data tile. The reversed inner path puts all ink inside it.
        outer = [(x, y), (x + width, y), (x + width, y + height), (x, y + height), (x, y)]
        inner = [
            (x + dx, y + dy),
            (x + dx, y + height - dy),
            (x + width - dx, y + height - dy),
            (x + width - dx, y + dy),
            (x + dx, y + dy),
        ]
        codes = [
            MplPath.MOVETO,
            MplPath.LINETO,
            MplPath.LINETO,
            MplPath.LINETO,
            MplPath.CLOSEPOLY,
        ] * 2
        return MplPath(outer + inner, codes)

    def contrast(val):
        rgb = np.array(cmap(norm(val))[:3])
        y = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4) @ [
            0.2126,
            0.7152,
            0.0722,
        ]
        return "white" if y < 0.183 else "#19242B"

    text(5, 10, "GWAS heritability enrichment by sequence conservation", 10.2, weight="bold")
    text(
        5,
        21,
        "S-LDSC background: union of accessible peaks across 131 embryonic cell subtypes",
        6.05,
        color=muted,
    )
    label = L + mw + 5
    text(label, 32.7, "GWAS phenotype", 5.95, weight="bold")
    text(W - 5, 32.7, "Study ID", 5.95, weight="bold", ha="right")
    for i in range(22):
        r = data[0, i, 0]
        y = T + (i + 0.5) * rh
        text(label, y, r["Figure label"], 5.05)
        text(W - 5, y, r["Original ID"], 5.0, ha="right", color=muted)
    for x1, y1, x2, y2 in tree:
        line(4.1 + x1 * (L - 5.7), T + y1 * mh, 4.1 + x2 * (L - 5.7), T + y2 * mh, "#63737B", 0.35)
    axes = []
    for g, name in enumerate(groups):
        xx = L + g * (panel + gap)
        ax = fig.add_axes([xx / W, 1 - bottom / H, panel / W, mh / H], label=name)
        axes.append(ax)
        mat = np.array(
            [
                [float(data[g, i, j]["S-LDSC coefficient Z score"]) for j in range(11)]
                for i in range(22)
            ]
        )
        ax.pcolormesh(
            np.arange(12),
            np.arange(23),
            mat,
            cmap=cmap,
            norm=norm,
            shading="flat",
            antialiased=False,
            linewidth=0,
            rasterized=False,
        )
        ax.set(xlim=(0, 11), ylim=(22, 0))
        ax.set_axis_off()
        ax.vlines(np.arange(1, 11), 0, 22, color="#BCC7CD", lw=0.15, alpha=0.55)
        ax.hlines(np.arange(1, 22), 0, 11, color="#BCC7CD", lw=0.15, alpha=0.55)
        # A thin panel border is drawn behind the designation frames.
        ax.add_patch(
            Rectangle(
                (0, 0), 11, 22, edgecolor="#86969C", facecolor="none", linewidth=0.23, zorder=2
            )
        )
        for i in range(22):
            for j in range(11):
                r = data[g, i, j]
                if r["Designated subtype"] == "Yes":
                    ax.add_patch(
                        PathPatch(
                            ring(j, i, 1, 1, 0.35 / cw, 0.35 / rh),
                            facecolor="#172229",
                            edgecolor="none",
                            lw=0,
                            zorder=4,
                            antialiased=False,
                        )
                    )
                stars = int(r["Number of significance stars"])
                if stars:
                    offsets = (np.arange(stars) - (stars - 1) / 2) * 1.19 / cw
                    ax.scatter(
                        j + 0.5 + offsets,
                        np.full(stars, i + 0.5),
                        s=1.46**2,
                        marker=(5, 1, 0),
                        facecolor=contrast(mat[i, j]),
                        edgecolors="none",
                        lw=0,
                        zorder=5,
                    )
                elif r["Significance mark"] == "dot":
                    ax.scatter(
                        [j + 0.5],
                        [i + 0.5],
                        s=1.40**2,
                        facecolor=contrast(mat[i, j]),
                        edgecolors="none",
                        lw=0,
                        zorder=5,
                    )
        for j, c in enumerate(cols):
            x = xx + j * cw
            rect(x, bottom + 1.15, cw, 1.7, color[j])
            text(
                x + cw / 2,
                bottom + 4.2 + (14.4 if j % 2 else 0),
                c,
                5.0,
                rotation=90,
                rotation_mode="anchor",
                ha="right",
                va="center",
                color=muted,
            )
        line(xx, bottom + 38.0, xx + panel, bottom + 38.0, "#8C999E", 0.28)
        if g == 0:
            text(xx + panel / 2, bottom + 44.4, "All peaks", 5.7, weight="bold", ha="center")
        else:
            text(xx + panel / 2, bottom + 41.8, name, 5.65, weight="bold", ha="center")
            text(xx + panel / 2, bottom + 47.9, "conservation", 5.65, weight="bold", ha="center")
    text(label, bottom + 9, "S-LDSC coefficient Z", 5.8, weight="bold")
    cbax = fig.add_axes(
        [label / W, 1 - (bottom + 21) / H, (W - 7 - label) / W, 3.6 / H], label="scale"
    )
    cb = fig.colorbar(
        mpl.cm.ScalarMappable(norm=norm, cmap=cmap),
        cax=cbax,
        orientation="horizontal",
        ticks=[-8, -4, 0, 4, 8],
    )
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor("face")
    cb.solids.set_linewidth(0.18)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=5.0, length=1.5, width=0.35, pad=0.7, labelcolor=muted)
    for j, c in enumerate(cols):
        k, r = divmod(j, 4)
        x = [5, 128, 250][k]
        y = 209 + 7.3 * r
        rect(x, y - 1.9, 3.9, 3.8, color[j])
        text(x + 6.2, y, c, 5.3, color=muted)
        text(x + 24, y, names[j], 5.5)
    line(5, 237.7, W - 5, 237.7, "#AAB6BA", 0.32)
    y = 246
    fig.add_artist(
        PathPatch(
            ring(5 / W, 1 - (y + 2.1) / H, 4.2 / W, 4.2 / H, 0.4 / W, 0.4 / H),
            facecolor="#172229",
            edgecolor="none",
            transform=fig.transFigure,
        )
    )
    text(12, y, "Designated subtype", 5.5)
    text(70, y, "Positive enrichment", 5.5, weight="bold")
    for x, n, term in [
        (139, 0, "0.001 ≤ q < 0.05"),
        (192, 1, "q < 0.001"),
        (243, 2, "q < 0.0001"),
        (303, 3, "q < 0.00001"),
    ]:
        for j in range(max(1, n)):
            fig.add_artist(
                Line2D(
                    [(x + j * 2.2) / W],
                    [1 - y / H],
                    marker="o" if n == 0 else (5, 1, 0),
                    markersize=1.9 if n == 0 else 2.45,
                    markerfacecolor=ink,
                    markeredgewidth=0,
                    ls="none",
                    transform=fig.transFigure,
                )
            )
        text(x + 2 + max(1, n) * 2.2, y, term, 5.4)
    text(
        5,
        258,
        "BH adjustment within each peak group across 54,365 tests (415 GWAS × 131 cell subtypes).",
        5.6,
        color=muted,
    )
    fig.canvas.draw()
    check_alignment(fig, axes, (74 * mm - 3 * gap) / 4, 40 * mm, "row")
    fig.savefig(
        out / (stem + ".pdf"),
        dpi=600,
        metadata={
            "Title": "GWAS heritability enrichment by sequence conservation",
            "Subject": "Heatmap matrix 74 × 40 mm, 22 GWAS × 11 subtypes × 4 peak groups",
        },
    )
    fig.savefig(out / (stem + ".svg"), dpi=600)

    plt.close(fig)
