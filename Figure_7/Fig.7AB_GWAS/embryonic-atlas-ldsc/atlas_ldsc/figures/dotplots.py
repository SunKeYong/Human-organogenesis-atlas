"""Eight all-peaks panels with the three smallest P values marked per study."""

import math

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import Bbox

from ..common import (
    CELL,
    GROUP,
    GROUPS,
    ID,
    P,
    Q,
    check,
    panels,
    read_config,
    write_table,
)
from . import check_alignment


def draw(frame, out):
    selected = panels()["dotplots"]
    name = "dotplots"
    dest = out
    full = frame[frame[GROUP] == GROUPS[0]]
    order = read_config("subtype.color.txt")
    ids = [r["Subtype_ID_Num"] for r in order]
    classes = [c.split(".")[0] for c in ids]
    colors = [r["Major_ID_color"] for r in order]
    raw = P
    qval = Q
    data = {s: full[full[ID] == s].set_index(CELL, drop=False).to_dict("index") for s in selected}
    n = int((full[Q] < 0.01).sum())
    m = len(full)
    check(n > 0, "No 1% FDR threshold is defined")
    cut = -math.log10(0.01 * n / m)
    class_names = [
        "Neurons and neural progenitors",
        "Epithelia and organ progenitors",
        "Erythroid and megakaryocytic",
        "Ocular, islet and other subtypes",
        "Hepatocytes",
        "Mesoderm and mesenchyme",
        "Muscle",
        "Developing central nervous system",
        "Neural crest and peripheral neurons",
        "Immune and hematopoietic",
        "Endothelial and perivascular",
    ]
    class_colors = dict(zip(classes, colors))
    wide_font = plt.rcParams["font.family"][0] == "DejaVu Sans"
    W, H = 346.0, 840.0
    mm = 72 / 25.4
    L = 26.0
    R = L + 38 * mm
    x0 = -1.1
    span = 134.2
    first, step = 57.0, 90.5
    plot_offset, height = 10.0, 25 * mm
    fig = plt.figure(figsize=(W / 72, H / 72), dpi=320, facecolor="white")
    ink = "#20282D"
    muted = "#46565F"
    rule = "#BBC5C9"
    ref = "#707B81"

    def txt(x, y, s, sz=7, **kw):
        return fig.text(
            x / W,
            1 - y / H,
            s,
            fontsize=sz,
            color=kw.pop("color", ink),
            ha=kw.pop("ha", "left"),
            va=kw.pop("va", "center"),
            **kw,
        )

    def rect(x, y, w, h, fill, edge="none", lw=0):
        fig.add_artist(
            Rectangle(
                (x / W, 1 - (y + h) / H),
                w / W,
                h / H,
                transform=fig.transFigure,
                facecolor=fill,
                edgecolor=edge,
                linewidth=lw,
            )
        )

    def figline(x, y, xx, yy, color, lw=0.5, ls="solid"):
        fig.add_artist(
            Line2D(
                [x / W, xx / W],
                [1 - y / H, 1 - yy / H],
                transform=fig.transFigure,
                color=color,
                linewidth=lw,
                linestyle=ls,
                solid_capstyle="butt",
            )
        )

    def figdot(x, y, d):
        fig.add_artist(
            Line2D(
                [x / W],
                [1 - y / H],
                transform=fig.transFigure,
                marker="o",
                markersize=d,
                markerfacecolor="#7F8D96",
                markeredgecolor="none",
                markeredgewidth=0,
                linestyle="None",
            )
        )

    txt(7, 12, "B", 12.1, fontweight="bold")
    txt(21, 12, "Cell subtype enrichment for selected GWAS", 12.1, fontweight="bold")
    txt(21, 26, "All accessible peaks  ·  Panel-specific y-axis scales", 7.7, color=muted)
    figdot(15, 40, 1.35)
    txt(20, 40, "q ≥ 0.01", 6.4)
    figdot(57, 40, 2.85)
    txt(62, 40, "q < 0.01", 6.4)
    figline(97, 40, 107, 40, ref, 0.55, (0, (3, 2)))
    txt(111, 40, f"1% FDR threshold ({cut:.2f})", 6.4)
    txt(206, 40, "Three strongest cell subtypes", 7.1, fontweight="bold")
    txt(
        5.7,
        419,
        "−log₁₀(one-sided P)",
        7.5,
        fontfamily="DejaVu Sans",
        rotation=90,
        rotation_mode="anchor",
        ha="center",
    )

    # Point labels are placed in physical coordinates, respecting the other points, labels and reference line.
    def place_numbers(ax, ys, hit, ranked, upper, low, fixed=None):
        xval = np.arange(1, 132)
        sx = (xval - x0) * (R - L) / span
        sy = (ys - low) * height / (upper - low)
        liney = (cut - low) * height / (upper - low)
        boundaries = np.array(
            [(j + 0.5 - x0) * (R - L) / span for j in range(1, 131) if classes[j - 1] != classes[j]]
        )
        taken = []
        ann = []
        leaders = []
        for rank, i in enumerate(ranked[:3], 1):
            best = None
            for ddy in (7.0, 10.0, 14.0, 18.0, -8.0, -12.0, 21.0):
                for ddx in (0.0, -5.0, 5.0, -9.0, 9.0, -14.0, 14.0, -20.0, 20.0):
                    x = sx[i] + ddx
                    y = sy[i] + ddy
                    if not (3.5 < x < R - L - 3.5 and 4.6 < y < height - 4.8):
                        continue
                    if np.min(np.abs(boundaries - x)) < 2.85:
                        continue
                    if any(abs(x - a) < 6.5 and abs(y - b) < 8.5 for a, b in taken):
                        continue
                    if abs(y - liney) < 3.5:
                        continue
                    ttest = np.linspace(0, 1, 25)
                    lx = sx[i] + (x - sx[i]) * ttest
                    ly = sy[i] + (y - sy[i]) * ttest
                    if any(np.any((np.abs(lx - a) < 3) & (np.abs(ly - b) < 4)) for a, b in taken):
                        continue
                    if any(
                        np.any((np.abs(xx - x) < 3) & (np.abs(yy - y) < 4)) for xx, yy in leaders
                    ):
                        continue
                    dx = np.maximum(np.abs(sx - x) - 2.6, 0)
                    dy = np.maximum(np.abs(sy - y) - 3.2, 0)
                    ds = np.hypot(dx, dy) - np.where(hit, 1.45, 0.66)
                    dxl = x - sx[i]
                    dyl = y - sy[i]
                    length = math.hypot(dxl, dyl)
                    t = ((sx - sx[i]) * dxl + (sy - sy[i]) * dyl) / (length * length)
                    dl = np.hypot(sx - (sx[i] + t * dxl), sy - (sy[i] + t * dyl))
                    crossed = np.count_nonzero((t > 0.18) & (t < 0.82) & (dl < 1.45))
                    penalty = (
                        np.maximum(1.2 - ds, 0).sum() * 20
                        + crossed * 5.0
                        + 0.58 * length
                        + 0.32 * abs(ddx)
                        + (3 if ddy < 0 else 0)
                    )
                    if best is None or penalty < best[0]:
                        best = (penalty, x, y, ddx, ddy)
            assert best is not None
            _, x, y, ddx, ddy = best
            taken.append((x, y))
            if fixed:
                ddx, ddy = fixed[rank - 1]
                x, y = sx[i] + ddx, sy[i] + ddy
                taken[-1] = (x, y)
            ttest = np.linspace(0, 1, 25)
            leaders.append((sx[i] + ddx * ttest, sy[i] + ddy * ttest))
            length = math.hypot(ddx, ddy)
            start_gap = 1.88 if hit[i] else 1.12
            label_gap = 3.85
            if length > start_gap + label_gap + 1.6:
                start = (sx[i] + ddx * start_gap / length, sy[i] + ddy * start_gap / length)
                end = (x - ddx * label_gap / length, y - ddy * label_gap / length)
                ax.plot(
                    [start[0] / (R - L), end[0] / (R - L)],
                    [start[1] / height, end[1] / height],
                    transform=ax.transAxes,
                    lw=0.34,
                    color="#58666F",
                    solid_capstyle="butt",
                    zorder=2.5,
                )
            obj = ax.text(
                x / (R - L),
                y / height,
                str(rank),
                transform=ax.transAxes,
                ha="center",
                va="center",
                fontsize=5.7,
                fontweight="bold",
                color=ink,
                zorder=8,
            )
            ann.append(obj)
        return ann

    axes = []
    outputs = []
    for k, s in enumerate(selected):
        panel_top = first + k * step
        plot_top = panel_top + plot_offset
        bottom = plot_top + height
        ds = [data[s][c] for c in ids]
        title = ds[0]["Analyzed phenotype"]
        assert all(
            r["Cell subtype"] == c["Subtype_ID_Num_type"].split(":", 1)[1]
            for r, c in zip(ds, order)
        )
        ys = -np.log10([float(r[raw]) for r in ds])
        hit = np.array([float(r[qval]) < 0.01 for r in ds])
        x = np.arange(1, 132)
        check(np.array_equal(ys >= cut, hit), "The FDR cutoff disagrees with the supplied q-values")
        ranks = np.lexsort((x, -ys))
        rank_by_col = np.argsort(ranks) + 1
        rect(11, panel_top - 5.7, W - 17, 11.4, "#EEF1F2")
        txt(15, panel_top, title, 6.3 if wide_font else 7.7, fontweight="bold")
        txt(231, panel_top, s, 6.5, color=muted, ha="right")
        txt(336, panel_top, f"{int(hit.sum())} of 131 at q < 0.01", 6.45, color=muted, ha="right")
        ax = fig.add_axes([L / W, 1 - bottom / H, (R - L) / W, height / H], label=s)
        axes.append(ax)
        peak = float(max(ys.max(), cut))
        interval = 1.0 if peak < 4.0 else 2.0 if peak < 9.0 else 4.0 if peak < 14.0 else 5.0
        upper = math.ceil(peak * 1.12 / interval) * interval
        low = -0.055 * upper
        ax.set_xlim(x0, x0 + span)
        ax.set_ylim(low, upper)
        ax.set_yticks(np.arange(0, upper + 0.01, interval))
        ax.tick_params(axis="y", labelsize=5.7, pad=2, length=2.0, width=0.45, color=muted)
        ax.set_xticks([])
        for spine in ["right", "top"]:
            ax.spines[spine].set_visible(False)
        for spine in ["left", "bottom"]:
            ax.spines[spine].set(color="#96A4AA", linewidth=0.45)
        for j in range(1, 131):
            if classes[j - 1] != classes[j]:
                ax.axvline(j + 0.5, color="#DEE4E5", linewidth=0.24, zorder=0)
        ax.axhline(cut, color=ref, lw=0.48, dashes=(3, 2.4), zorder=1)
        for flag, diam in [(False, 1.35), (True, 2.85)]:
            ix = np.where(hit == flag)[0]
            ax.scatter(
                x[ix],
                ys[ix],
                s=diam**2,
                c=[colors[j] for j in ix],
                marker="o",
                edgecolors="none",
                linewidths=0,
                zorder=3 + int(flag),
            )
        offsets = [(-11, 3), (-12, -3), (-14, -2.5)] if s == "GWAS-333" else None
        place_numbers(ax, ys, hit, ranks, upper, low, offsets)
        for npos, j in enumerate(ranks[:3], 1):
            yy = plot_top + 12 + (npos - 1) * 22.5
            txt(146, yy, str(npos), 6.6, fontweight="bold")
            rect(155, yy - 2.45, 4.9, 4.9, colors[j])
            txt(164, yy, ids[j], 6.3, color=muted)
            txt(189, yy, ds[j]["Cell subtype"], 6.25)
        for j, r in enumerate(ds):
            outputs.append(
                {
                    "Panel order": k + 1,
                    "Subtype order": j + 1,
                    **r,
                    "Major class": classes[j],
                    "Annotation color": colors[j],
                    "-log10(one-sided P)": repr(float(ys[j])),
                    "Within-study rank by one-sided P": int(rank_by_col[j]),
                    "Labeled among top three": "Yes" if rank_by_col[j] <= 3 else "No",
                    "FDR < 0.01": "Yes" if hit[j] else "No",
                }
            )
    # Annotate the shared x ordering below the last panel.
    band_y = first + 7 * step + plot_offset + height + 2
    for j in range(131):
        left = L + (j + 0.5 - x0) * (R - L) / span
        rect(left, band_y, (R - L) / span + 0.004, 3.1, colors[j])
    txt(146, band_y + 1.5, "131 cell subtypes in atlas order (C1.1–C11.9)", 6.4, color=muted)
    fy = band_y + 11
    figline(11, fy, W - 6, fy, rule, 0.45)
    for j, clname in enumerate(class_names):
        col = j // 4
        row = j % 4
        xx = [11, 120, 227][col]
        yy = fy + 10 + row * 10.9
        major = "C" + str(j + 1)
        rect(xx, yy - 2.3, 4.6, 4.6, class_colors[major])
        txt(xx + 7.5, yy, major + "  " + clname, 5.1 if wide_font else 5.6)
    fig.canvas.draw()
    check_alignment(fig, axes, 38 * mm, 25 * mm, "column")
    fig.savefig(
        dest / (name + ".pdf"),
        dpi=400,
        metadata={
            "Title": "Cell subtype enrichment for selected GWAS",
            "Subject": "All-peaks S-LDSC; 131 subtypes per GWAS; BH adjustment across all 54,365 tests",
        },
    )

    fig.savefig(dest / (name + ".svg"), dpi=400)

    with PdfPages(out / "dotplots_individual.pdf") as pdf:
        for artist in fig.texts + fig.artists:
            artist.set_visible(False)
        for ax in axes:
            for other in axes:
                other.set_visible(ax is other)
            ax.set_yticks([])
            crop = ax.get_position()
            bounds = Bbox.from_bounds(crop.x0 * W / 72, crop.y0 * H / 72, 38 / 25.4, 25 / 25.4)
            pdf.savefig(fig, bbox_inches=bounds, pad_inches=0, dpi=400)
    plt.close(fig)
    write_table(pd.DataFrame(outputs), out / "dotplots_source.csv")
