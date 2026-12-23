"""Read the paper's fitted curves from its figure images.

Needs the paper's PDF (not distributed with this repository) and pymupdf:
    python scripts/digitize_figures.py path/to/paper.pdf
Writes data/digitized_curves.csv, which is committed so that the PDF is not
needed to run the comparison.

Method: the axis tick pixel positions below were located on the embedded
raster images. At each sampled day the script finds the line pixels in a
narrow column window. Curves are identified by their top-to-bottom order at
that day, chosen by inspecting the figure, NOT by closeness to this code's
simulation.
"""
import csv
import sys
from pathlib import Path

import numpy as np
import pymupdf

# figure: page index, image index, (px0, x0, px1, x1), (py0, y0, py1, y1),
# samples: list of (day, [curve names from top to bottom])
FIGURES = {
    "fig3": (2, 2, (112, 0, 1030, 18), (656, 0, 16, 4),
             [(d, ["control", "k2_0006", "k2_0012", "k2_0048"]) for d in (11.5, 13.5, 15.5)]),
    "fig6": (3, 2, (72, 0, 1016, 40), (567, 0, 86.5, 9),
             [(d, ["control", "45", "60"]) for d in (30, 34, 38, 39.5)]),
    "fig7": (4, 0, (43.5, 0, 517.5, 35), (389.5, 0, 144.5, 18),
             [(d, ["control_solid", "control_dashed", "treated_solid", "treated_dashed"])
              for d in (20.5, 22)] +
             [(d, ["control_solid", "control_dashed", "treated_dashed", "treated_solid"])
              for d in (29.5, 30)]),
    "fig8": (4, 1, (87, 0, 1036, 50), (700.5, 0, 215.5, 30),
             # The exp 2 control and exp 1 treated curves cross near Day 26.
             [(23.5, ["control_e1", "control_e2", "treated_e1", "treated_e2"]),
              (29.5, ["control_e1", "treated_e1", "control_e2", "treated_e2"])] +
             [(d, ["control_e1", "treated_e1", "treated_e2"]) for d in (33, 37)]),
    "fig9": (5, 0, (77, 0, 1035.5, 35), (662, 0, 221.5, 9),
             [(d, ["control", "qd11"]) for d in (18, 24, 28, 31)]),
    "fig10": (5, 1, (77, 0, 1035.5, 35), (770, 0, 329, 9),
              [(d, ["tid1", "bid4"]) for d in (21, 26, 30, 32)]),
    "fig12": (6, 1, (87.5, 0, 1036, 35), (738, 0, 252, 18),
              [(d, ["control", "15", "30"]) for d in (20.5, 25, 27, 30)]),
    "fig13a": (7, 0, (106, 0, 1005, 17), (473, 0, 8.5, 4.5),
               [(d, ["treated"]) for d in (9, 11, 13, 15.5)]),
    "fig13b": (7, 0, (107.5, 0, 995.5, 17), (1096.5, 0, 626, 4.5),
               [(d, ["control", "treated"]) for d in (11, 13, 14.5, 16.5)]),
}
# Inset panels to blank out: (right edge, bottom edge) in pixels.
INSETS = {"fig6": (625, 375), "fig7": (400, 185), "fig8": (705, 340),
          "fig9": (745, 355), "fig10": (635, 600), "fig12": (805, 370),
          "fig13a": (695, 365)}
HALF_WIDTH = 6

# Earlier days, during and soon after treatment. Days were picked where the
# curves are separate and, as far as possible, clear of data markers, then
# checked by overlaying the points on the images. CPT-11 before Day 23 (and
# Fig. 7 at Day 16) could not be read: markers cover the lines.
C7 = ["control_solid", "control_dashed", "treated_solid", "treated_dashed"]
C8 = ["control_e1", "control_e2", "treated_e1", "treated_e2"]
EARLY = {
    "fig6": [(d, ["control", "45", "60"]) for d in (23, 24, 29)],
    "fig7": [(d, C7) for d in (18, 21)],
    "fig8": [(d, C8) for d in (20, 23)],
    "fig9": [(d, ["control", "qd11"]) for d in (14.5, 16.5)],
    "fig10": [(d, ["tid1", "bid4"]) for d in (15.5, 17.5, 24.5)],
    "fig12": [(d, ["control", "15", "30"]) for d in (16, 18, 22)],
}


def load(doc, page, index):
    xref = doc[page].get_images(full=True)[index][0]
    pix = pymupdf.Pixmap(doc, xref)
    g = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)[..., 0]
    # Some images are stored white-on-black, others black-on-white.
    return g > 128 if np.median(g) < 128 else g < 128


def column_rows(ink, col, lo, hi):
    """Centres of the separate line segments in one pixel column."""
    rows = np.flatnonzero(ink[lo:hi, col]) + lo
    groups = []
    for r in rows:
        if groups and r - groups[-1][-1] <= 3:
            groups[-1].append(r)
        else:
            groups.append([r])
    return [(g[0] + g[-1]) / 2 for g in groups]


def line_rows(ink, col, n, lo, hi):
    """Row of each of n lines at column col, or None.

    Uses nearby columns that show exactly n segments, then fits a straight
    line per curve so that slope and dash gaps do not bias the value.
    """
    cols, rows = [], []
    for c in range(col - HALF_WIDTH, col + HALF_WIDTH + 1):
        found = column_rows(ink, c, lo, hi)
        if len(found) == n:
            cols.append(c - col)
            rows.append(found)
    if len(cols) < 2:
        return None
    rows = np.array(rows)
    return [float(np.polyfit(cols, rows[:, i], 1)[1]) for i in range(n)]


def main(pdf):
    doc = pymupdf.open(pdf)
    out = []
    for fig, (page, index, xa, ya, samples) in FIGURES.items():
        ink = load(doc, page, index).copy()
        if fig in INSETS:
            right, bottom = INSETS[fig]
            ink[:bottom, int(xa[0]) + 5:right] = False
        px = lambda d: xa[0] + (d - xa[1]) * (xa[2] - xa[0]) / (xa[3] - xa[1])
        val = lambda row: ya[1] + (ya[0] - row) * (ya[3] - ya[1]) / (ya[0] - ya[2])
        for day, names in sorted(samples + EARLY.get(fig, [])):
            top, bottom = int(ya[2]) - 8, int(ya[0]) - 4  # exclude the x axis
            rows = line_rows(ink, int(round(px(day))), len(names), top, bottom)
            if rows is None:
                print(f"skip {fig} day {day}: could not isolate {len(names)} lines")
                continue
            out += [(fig, name, day, round(val(r), 3)) for name, r in zip(names, rows)]
    path = Path(__file__).resolve().parents[1] / "data" / "digitized_curves.csv"
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["figure", "curve", "day", "weight_g"])
        w.writerows(out)
    print(f"wrote {len(out)} points to {path}")


if __name__ == "__main__":
    main(sys.argv[1])
