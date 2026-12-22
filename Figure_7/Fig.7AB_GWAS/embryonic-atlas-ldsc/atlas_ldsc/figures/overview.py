"""All-peaks overview in the fixed manuscript order."""

from itertools import groupby

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MplPath

from ..common import (
    CELL,
    GROUP,
    GROUPS,
    ID,
    Q,
    Z,
    check,
    panels,
    read_config,
    write_table,
)


def draw(frame, out):
    layout = panels()["overview"]
    base = out / "overview"
    full = frame[frame[GROUP] == GROUPS[0]]
    ids = layout["study_order"]
    cells = layout["subtype_order"]
    eligible = set(full.loc[full[Q] <= 0.05, ID])
    check(
        eligible == set(ids),
        "GWAS selection differs from the manuscript. Check the input or refresh the display order.",
    )
    q = full.pivot(index=ID, columns=CELL, values=Q).loc[ids, cells].to_numpy()
    z = full.pivot(index=ID, columns=CELL, values=Z).loc[ids, cells].to_numpy()
    subtypes = full.set_index(CELL)["Cell subtype"].to_dict()
    major = np.array([int(s.split(".")[0][1:]) for s in cells])
    hit = q <= 0.05
    sizes = np.bincount(major)[1:]
    counts = np.stack([hit[:, major == g].sum(axis=1) for g in range(1, 12)], axis=1)
    fraction = counts / sizes
    means = np.column_stack(
        [
            (z[:, major == g] * hit[:, major == g]).sum(axis=1) / np.maximum(1, counts[:, g - 1])
            for g in range(1, 12)
        ]
    )
    assigned = (
        np.argmax(np.where(fraction == fraction.max(axis=1, keepdims=True), means, -np.inf), axis=1)
        + 1
    )
    rows = full.drop_duplicates(ID).set_index(ID, drop=False).loc[ids].to_dict("records")
    for i, row in enumerate(rows):
        row["Display group"] = (
            "Broad" if hit[i].sum() >= layout["broad_min_subtypes"] else f"C{assigned[i]}"
        )
        row["Labeled in figure"] = "Yes" if row[ID] in layout["labels"] else "No"
    export = pd.DataFrame(q, columns=cells)
    export.insert(0, "Display group", [r["Display group"] for r in rows])
    export.insert(0, ID, ids)
    write_table(export, out / "overview_q.csv")
    nr, nc = q.shape
    check((nr, nc) == (361, 131), "Unexpected overview dimensions")
    lev = np.sum(q[:, :, None] <= np.array([0.05, 0.01, 0.001]), axis=2)
    lineages = np.array([int(s.split(".")[0][1:]) for s in cells])
    wide_font = plt.rcParams["font.family"][0] == "DejaVu Sans"
    extra_margin = 42 if wide_font else 0
    W, H = 520 + extra_margin, 659
    x0, x1 = 218 + extra_margin, 511 + extra_margin
    top, bottom = 143.5, 631.5
    dx, dy = (x1 - x0) / nc, (bottom - top) / nr
    fig = plt.figure(figsize=(W / 72, H / 72), dpi=320, facecolor="white")
    ink = "#1C252A"
    muted = "#47565E"

    def text(x, y, s, sz=7, **kwargs):
        return fig.text(
            x / W,
            1 - y / H,
            s,
            fontsize=sz,
            color=kwargs.pop("color", ink),
            ha=kwargs.pop("ha", "left"),
            va=kwargs.pop("va", "center"),
            **kwargs,
        )

    def line(x, y, xx, yy, clr=muted, lw=0.35):
        fig.add_artist(
            Line2D(
                [x / W, xx / W],
                [1 - y / H, 1 - yy / H],
                transform=fig.transFigure,
                color=clr,
                linewidth=lw,
                solid_capstyle="butt",
            )
        )

    def rect(x, y, w, h, col, edge="none", lw=0):
        fig.add_artist(
            Rectangle(
                (x / W, 1 - (y + h) / H),
                w / W,
                h / H,
                facecolor=col,
                edgecolor=edge,
                linewidth=lw,
                transform=fig.transFigure,
            )
        )

    text(8, 13, "A", 13, fontweight="bold")
    text(
        25,
        13,
        "GWAS enrichment in human embryonic cell subtypes",
        9.5 if wide_font else 11,
        fontweight="bold",
    )
    text(25, 29, "S-LDSC across all accessible peaks", 8, color=muted)
    text(25, 43, "Shown: GWAS with at least one subtype at q ≤ 0.05", 6.8, color=muted)
    text(25, 54, "BH correction across all 54,365 tests", 6.8, color=muted)
    colors = ["#FDF3E0", "#F8D59E", "#F19E6C", "#EB4729"]
    text(25, 69, "FDR of the S-LDSC coefficient", 6.2 if wide_font else 7.2, fontweight="bold")
    text(133, 69, "GWAS row groups", 7.2, fontweight="bold")
    broad_color = "#3F4D59"
    rect(133, 76.1, 8.0, 7.8, broad_color)
    text(145, 80, "Broad (≥42 subtypes)", 6.65)
    text(133, 93, "Other colors match the assigned", 6.25, color=muted)
    text(133, 102, "cell class in the top strip.", 6.25, color=muted)
    for k, lab in enumerate(["q > 0.05", "0.01 < q ≤ 0.05", "0.001 < q ≤ 0.01", "q ≤ 0.001"]):
        y = 80 + k * 11.7
        rect(25, y - 3.9, 10.5, 7.8, colors[k], edge="#B8AB9C", lw=0.25)
        text(40, y, lab, 6.9)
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
    palette_rows = read_config("subtype.color.txt")
    assert len(palette_rows) == nc
    cell_colors = {r["Subtype_ID_Num"]: r["Major_ID_color"] for r in palette_rows}
    assert set(cell_colors) == set(cells)
    assert all(
        r["Subtype_ID_Num_type"] == r["Subtype_ID_Num"] + ":" + subtypes[r["Subtype_ID_Num"]]
        for r in palette_rows
    )
    group_colors = {"Broad": broad_color}
    for j, name in enumerate(class_names, 1):
        col_idx = np.flatnonzero(lineages == j)
        a, b = col_idx[0], col_idx[-1] + 1
        x = x0 + dx * (a + b) / 2
        colors_in_group = {cell_colors[cells[i]] for i in col_idx}
        assert len(colors_in_group) == 1, (j, colors_in_group)
        group_colors["C" + str(j)] = colors_in_group.pop()
        rect(x0 + a * dx, top - 8, (b - a) * dx, 6.4, group_colors["C" + str(j)])
        line(x, top - 8.3, x, top - 13, clr="#53636A", lw=0.45)
        text(
            x,
            top - 15,
            "C" + str(j) + "  " + name,
            5.4 if wide_font else 5.9,
            ha="left",
            va="center",
            rotation=90,
            rotation_mode="anchor",
        )
    offset = 0
    for group, batch in groupby(rows, key=lambda r: r["Display group"]):
        size = sum(1 for _ in batch)
        rect(x0 - 4.3, top + offset * dy, 3.0, size * dy, group_colors[group])
        offset += size
    assert offset == nr
    ax = fig.add_axes(
        [x0 / W, 1 - bottom / H, (x1 - x0) / W, (bottom - top) / H], label="All accessible peaks"
    )
    ax.set_xlim(0, nc)
    ax.set_ylim(nr, 0)
    ax.set_facecolor(colors[0])
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set(color="#9B8E84", linewidth=0.44)
    # Trace a single compound outline per threshold so PDF viewers do not show seams between equal cells.
    for threshold in range(1, 4):
        mask = lev >= threshold
        padded = np.pad(mask, 1)
        edges = {}
        for y, x in zip(*np.nonzero(mask)):
            for missing, p1, p2, direction in (
                (not padded[y, x + 1], (x, y), (x + 1, y), 0),
                (not padded[y + 1, x + 2], (x + 1, y), (x + 1, y + 1), 1),
                (not padded[y + 2, x + 1], (x + 1, y + 1), (x, y + 1), 2),
                (not padded[y + 1, x], (x, y + 1), (x, y), 3),
            ):
                if missing:
                    edges.setdefault(p1, {})[direction] = p2
        points = []
        codes = []
        while edges:
            start = next(iter(edges))
            here = start
            direction = next(iter(edges[here]))
            points.append(here)
            codes.append(MplPath.MOVETO)
            while True:
                target = edges[here].pop(direction)
                if not edges[here]:
                    del edges[here]
                if target == start:
                    points.append(target)
                    codes.append(MplPath.CLOSEPOLY)
                    break
                points.append(target)
                codes.append(MplPath.LINETO)
                here = target
                direction = next(
                    k
                    for k in (
                        (direction + 1) % 4,
                        direction,
                        (direction - 1) % 4,
                        (direction + 2) % 4,
                    )
                    if k in edges[here]
                )
        ax.add_patch(
            PathPatch(
                MplPath(points, codes), facecolor=colors[threshold], edgecolor="none", linewidth=0
            )
        )
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    def width(s, pt):
        return (
            renderer.get_text_width_height_descent(
                s, FontProperties(family=plt.rcParams["font.family"][0], size=pt), False
            )[0]
            * 72
            / fig.dpi
        )

    label_x = x0 - 15.0
    labels = [(i, r) for i, r in enumerate(rows) if r["Labeled in figure"] == "Yes"]
    N = len(labels)
    assert N == 57
    # Move labels only as much as needed to prevent overlapping text. Use isotonic regression on the gap-adjusted y positions.
    gap = 7.85
    targets = np.array([top + (loc + 0.5) * dy for loc, _ in labels])
    blocks = []
    for i, val in enumerate(targets - gap * np.arange(N)):
        blocks.append([i, i + 1, float(val), 1])
        while len(blocks) > 1 and blocks[-2][2] > blocks[-1][2]:
            a, b = blocks[-2:]
            n = a[3] + b[3]
            blocks[-2:] = [[a[0], b[1], (a[2] * a[3] + b[2] * b[3]) / n, n]]
    pos = np.zeros(N)
    for a, b, v, _ in blocks:
        pos[a:b] = v
    pos = np.clip(pos, top + 0.5 * gap, bottom - 0.5 * gap - (N - 1) * gap) + np.arange(N) * gap
    assert (np.diff(pos) >= gap - 1e-7).all()
    for part, (loc, row) in enumerate(labels):
        sid = row["Supplement ID"]
        lab = row["Analyzed phenotype"] + " (" + sid + ")"
        size = 6.35 if width(lab, 6.35) <= label_x - 17 else 5.0
        assert width(lab, size) <= label_x - 17
        yy = pos[part]
        target = top + (loc + 0.5) * dy
        text(label_x, yy, lab, size, ha="right")
        line(label_x + 1.5, yy, label_x + 4.2, yy, clr="#5C6466", lw=0.29)
        line(label_x + 4.2, yy, x0 - 7.3, target, clr="#5C6466", lw=0.29)
        line(x0 - 7.3, target, x0 - 4.9, target, clr="#5C6466", lw=0.29)
    text(
        7.5,
        (bottom + top) / 2,
        "361 GWAS datasets",
        8.0,
        ha="center",
        rotation=90,
        rotation_mode="anchor",
    )
    text((x0 + x1) / 2, bottom + 12, "131 cell subtypes", 8.3, ha="center")
    fig.canvas.draw()
    fig.savefig(
        base.with_suffix(".pdf"),
        dpi=400,
        metadata={
            "Title": "S-LDSC enrichment across 361 displayed GWAS datasets and 131 human embryonic cell subtypes",
            "Subject": "All accessible peaks; BH-adjusted one-sided coefficient P values across all 54,365 tests; rows grouped by breadth and class coverage",
            "Creator": "Matplotlib",
        },
    )
    fig.savefig(base.with_suffix(".svg"))
    plt.close(fig)
