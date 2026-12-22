"""Publication figures for the 415-study release."""

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
from matplotlib import font_manager

from ..common import check


def check_alignment(fig, axes, width, height, direction):
    """Measure the final plotting areas in points."""
    fig.canvas.draw()
    boxes = np.asarray([ax.get_window_extent().bounds for ax in axes]) * 72 / fig.dpi
    check(np.allclose(boxes[:, 2:], [width, height], rtol=0, atol=0.01), "Panel sizes differ")
    fixed = 1 if direction == "row" else 0
    check(np.ptp(boxes[:, fixed]) < 0.01, "Panel origins differ")
    check(np.ptp(np.diff(boxes[:, 1 - fixed])) < 0.01, "Panel spacing differs")


def render(frame, out):
    from . import conservation, density, dotplots, overview

    available = {f.name for f in font_manager.fontManager.ttflist}
    font = next(f for f in ["Arial", "Liberation Sans", "DejaVu Sans"] if f in available)
    settings = {
        "font.family": font,
        "font.size": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": True,
        "text.parse_math": False,
    }
    folder = out / "figures"
    folder.mkdir(exist_ok=True, parents=True)
    with mpl.rc_context(settings):
        for plot in (overview, dotplots, conservation, density):
            plot.draw(frame, folder)
