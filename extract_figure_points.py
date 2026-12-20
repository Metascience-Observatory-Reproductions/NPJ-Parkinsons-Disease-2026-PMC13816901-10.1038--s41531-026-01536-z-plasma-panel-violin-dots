"""Read the plotted dots of Figure 5A out of the article PDF and convert them to axis units.

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.1038--s41531-026-01536-z.pdf (open access, CC BY-NC-ND 4.0; not redistributed here:
https://doi.org/10.1038/s41531-026-01536-z, page 6).

Figure 5A ("Differential Expression of Top 5 Plasma Biomarkers") has five violin panels
(FAM3B, ACTA2, ATL3, PEBP4, BTNL10P), each with a Subtype 1 and a Subtype 2 violin and one black
dot per patient. Writes three CSV files that the other scripts read:

  <name>.csv          one row per dot: protein, group, dot number (drawing order within the
                      violin), PDF x and y (pt), the NPX (Z-score) value read off the y axis, and
                      the horizontal offset from the violin's centre in category widths
  axes.csv            the y-axis tick marks of every panel (PDF y and tick label)
  violin_lines.csv    the three dashed lines drawn inside each violin (y in pt and in Z-score)

How it works: every dot is a filled black circle (8 Bezier curves, 1.27 pt wide); its centre is
the centre of its bounding box. The tick marks are short horizontal lines left of each panel's
y axis. The figure's text is drawn as outlines, not as text, so the tick labels cannot be read
from the PDF; they are written below (TICK_LABELS) as printed on the figure, top to bottom.
value = a + b * y_pt is fitted over each panel's ticks by least squares (the largest tick
residual is printed). The x tick marks below each panel are the centres of the two violins:
the offset of a dot is (x - centre) / (distance between the two centres).

Run:  python extract_figure_points.py
"""

import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s41531-026-01536-z.pdf"
NAME = "NPJ-Parkinsons-Disease-2026-PMC13816901-10.1038--s41531-026-01536-z-plasma-panel-violin-dots"
OUT = HERE / f"{NAME}.csv"
PAGE = 6
FIG_TOP, FIG_BOTTOM = 70.0, 215.0          # Figure 5A on page 6 (pt)
PROTEINS = ["FAM3B", "ACTA2", "ATL3", "PEBP4", "BTNL10P"]   # panels, left to right
GROUPS = ["Subtype 1", "Subtype 2"]
# y tick labels of each panel, top to bottom, as printed on the figure
TICK_LABELS = {
    "FAM3B": [2.0, 1.5, 1.0, 0.5, 0.0, -0.5, -1.0, -1.5, -2.0],
    "ACTA2": [1.5, 1.0, 0.5, 0.0, -0.5, -1.0],
    "ATL3": [2.0, 1.5, 1.0, 0.5, 0.0, -0.5, -1.0, -1.5, -2.0],
    "PEBP4": [1.5, 1.0, 0.5, 0.0, -0.5, -1.0],
    "BTNL10P": [2.0, 1.5, 1.0, 0.5, 0.0, -0.5, -1.0, -1.5],
}


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[PAGE - 1]
    dots, yticks, xticks, dashes = [], {}, [], []
    for order, d in enumerate(page.get_drawings()):
        r = d["rect"]
        if r.y0 < FIG_TOP or r.y1 > FIG_BOTTOM:
            continue
        ops = "".join(it[0] for it in d["items"])
        if d.get("type") == "f" and ops == "c" * 8 and 1.2 < r.width < 1.4 and abs(r.width - r.height) < 0.05:
            dots.append({"order": order, "x": (r.x0 + r.x1) / 2, "y": (r.y0 + r.y1) / 2})
        elif d.get("type") == "s" and ops == "l" and r.height == 0 and 1 < r.width < 2:
            yticks.setdefault(round(r.x1, 2), []).append(r.y0)
        elif d.get("type") == "s" and ops == "l" and r.width == 0 and 1 < r.height < 2:
            xticks.append(r.x0)
        elif d.get("type") == "s" and d.get("dashes") not in (None, "[] 0"):
            for it in d["items"]:
                if it[0] == "l" and abs(it[1].y - it[2].y) < 1e-3:
                    kind = "median" if d["dashes"].startswith("[ 1.3") else "quartile"
                    dashes.append({"x0": it[1].x, "x1": it[2].x, "y": it[1].y, "kind": kind})

    axis_x = sorted(yticks)                     # one y axis per panel, left to right
    xticks.sort()
    assert len(axis_x) == 5 and len(xticks) == 10, (len(axis_x), len(xticks))
    fits, axes_rows = {}, []
    for prot, ax in zip(PROTEINS, axis_x):
        ys = np.array(sorted(yticks[ax]))
        labels = np.array(TICK_LABELS[prot])
        assert len(ys) == len(labels), prot
        b, a = np.polyfit(ys, labels, 1)
        fits[prot] = (a, b)
        print(f"{prot}: {len(ys)} ticks, Z = {a:.6f} + {b:.7f} * y_pt, largest tick residual "
              f"{np.abs(a + b * ys - labels).max():.6f}")
        for y, lab in zip(ys, labels):
            axes_rows.append({"protein": prot, "tick_y_pt": f"{y:.4f}", "tick_label": f"{lab:g}"})

    def place(x):
        """(protein, group, centre x, category width) of the violin nearest to x."""
        k = int(np.argmin([abs(x - c) for c in xticks]))
        prot = PROTEINS[k // 2]
        width = xticks[2 * (k // 2) + 1] - xticks[2 * (k // 2)]
        return prot, GROUPS[k % 2], xticks[k], width

    dots.sort(key=lambda d: d["order"])
    rows, count = [], {}
    for d in dots:
        prot, grp, centre, width = place(d["x"])
        count[(prot, grp)] = count.get((prot, grp), 0) + 1
        a, b = fits[prot]
        rows.append({"protein": prot, "group": grp, "dot": count[(prot, grp)], "draw_order": d["order"],
                     "x_pt": f"{d['x']:.4f}", "y_pt": f"{d['y']:.4f}", "npx_z": f"{a + b * d['y']:.6f}",
                     "x_offset": f"{(d['x'] - centre) / width:.6f}"})
    # the dots of each violin are drawn as one consecutive run
    seq = [(r["protein"], r["group"]) for r in rows]
    runs = [seq[0]] + [s for p, s in zip(seq, seq[1:]) if s != p]
    assert len(runs) == 10 and len(set(runs)) == 10, runs

    line_rows = []
    for ln in dashes:
        prot, grp, _, _ = place((ln["x0"] + ln["x1"]) / 2)
        a, b = fits[prot]
        line_rows.append({"protein": prot, "group": grp, "kind": ln["kind"], "y_pt": f"{ln['y']:.4f}",
                          "npx_z": f"{a + b * ln['y']:.6f}"})
    line_rows.sort(key=lambda r: (PROTEINS.index(r["protein"]), r["group"], -float(r["npx_z"])))

    for path, data in ((OUT, rows), (HERE / "axes.csv", axes_rows), (HERE / "violin_lines.csv", line_rows)):
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
    sizes = sorted(set(count.values()))
    print(f"wrote {OUT.name}: {len(rows)} dots in {len(count)} violins ({sizes} dots each); "
          f"axes.csv; violin_lines.csv ({len(line_rows)} dashed lines)")
    fig3_dots()


def fig3_dots():
    """Figure 3D (SCOPA-AUT) and 3E (RBD) on page 4: the per-patient dots of the two violin panels.

    Written as PDF positions only (fig3de_dots.csv), for counting the dots per subtype and for
    screening them against the generator (screen/). Each dot is a filled black circle 1.68 pt wide.
    """
    page = fitz.open(str(PDF))[3]
    centres = {"D": (102.0, 141.37), "E": (268.38, 307.75)}   # x tick marks under Subtype 1, 2
    rows, count = [], {}
    for order, d in enumerate(page.get_drawings()):
        r = d["rect"]
        ops = "".join(it[0] for it in d["items"])
        if not (d.get("type") == "f" and ops == "c" * 8 and 1.6 < r.width < 1.75 and 220 < r.y0 < 320):
            continue
        x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        panel, k = min(((p, k) for p in centres for k in (0, 1)), key=lambda t: abs(x - centres[t[0]][t[1]]))
        grp = GROUPS[k]
        count[(panel, grp)] = count.get((panel, grp), 0) + 1
        rows.append({"panel": f"Figure 3{panel}", "group": grp, "dot": count[(panel, grp)], "draw_order": order,
                     "x_pt": f"{x:.4f}", "y_pt": f"{y:.4f}"})
    with open(HERE / "fig3de_dots.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote fig3de_dots.csv: " + ", ".join(f"{p} {g}: {n}" for (p, g), n in count.items()))


if __name__ == "__main__":
    main()
