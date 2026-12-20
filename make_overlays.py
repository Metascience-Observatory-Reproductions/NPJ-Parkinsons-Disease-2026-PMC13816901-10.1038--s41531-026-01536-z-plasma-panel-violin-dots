"""Draw the generated values of Figure 5A next to the dots measured in the article PDF.

The article is licensed CC BY-NC-ND 4.0, which does not allow sharing adapted material. The
committed image therefore contains no pixels of the published figure:

  overlays/figure_5_overlay.png   Figure 5A replotted from the dot positions measured in the PDF
                                  (grey dots, same axes and tick values as the published panels),
                                  with a red ring on every dot replay.py reproduces and a black +
                                  at the generated value (measured horizontal position, generated
                                  height).

With the PDF in sources/, it also writes, for local checking only (not committed):

  sources/overlays_local/figure_5_overlay_on_pdf.png   the published crop, and the same crop with
                                  the rings and + markers drawn on it, converted to page
                                  coordinates with the tick calibration of extract_figure_points.py.

Reads the points CSV, axes.csv and compare.csv (run replay.py first).
Run:  python make_overlays.py      (needs numpy, matplotlib; pymupdf for the local image)
"""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
NAME = "NPJ-Parkinsons-Disease-2026-PMC13816901-10.1038--s41531-026-01536-z-plasma-panel-violin-dots"
PDF = HERE / "sources" / "10.1038--s41531-026-01536-z.pdf"
PROTEINS = ["FAM3B", "ACTA2", "ATL3", "PEBP4", "BTNL10P"]
GROUPS = ["Subtype 1", "Subtype 2"]
TOL = 0.0005                      # as in replay.py
CROP = (60, 72, 545, 212)          # Figure 5A on page 6, PDF points
LABEL = {"FAM3B": ("draws 0-56", "draws 57-113", "0.8 + 0.4 z", "-0.5 + 0.4 z"),
         "ACTA2": ("draws 114-170", "draws 171-227", "0.6 + 0.3 z", "-0.4 + 0.3 z"),
         "ATL3": ("draws 228-284", "draws 285-341", "-0.6 + 0.35 z", "0.7 + 0.35 z"),
         "PEBP4": ("draws 342-398", "draws 399-455", "-0.4 + 0.3 z", "0.5 + 0.3 z"),
         "BTNL10P": ("draws 456-512", "draws 513-569", "0.5 + 0.4 z", "-0.3 + 0.4 z")}


def load():
    pts = {(r["protein"], r["group"], r["dot"]): r for r in csv.DictReader(open(HERE / f"{NAME}.csv", encoding="utf-8"))}
    cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
    ticks = defaultdict(list)
    for r in csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")):
        ticks[r["protein"]].append((float(r["tick_y_pt"]), float(r["tick_label"])))
    return pts, cmp_rows, ticks


def replot(pts, cmp_rows, ticks):
    n_rep = sum(abs(float(r["published"]) - float(r["generated"])) <= TOL for r in cmp_rows)
    worst = max(abs(float(r["published"]) - float(r["generated"])) for r in cmp_rows)
    fig, axes = plt.subplots(1, 5, figsize=(15, 4.6))
    for ax, prot in zip(axes, PROTEINS):
        labs = [t[1] for t in ticks[prot]]
        ax.set_ylim(min(labs) - 0.25, max(labs) + 0.25)
        ax.set_yticks(labs)
        for k, grp in enumerate(GROUPS):
            rows = [r for r in cmp_rows if r["protein"] == prot and r["group"] == grp]
            xs = np.array([k + float(pts[(prot, grp, r["dot"])]["x_offset"]) for r in rows])
            pub = np.array([float(r["published"]) for r in rows])
            gen = np.array([float(r["generated"]) for r in rows])
            ok = np.abs(pub - gen) <= TOL
            ax.scatter(xs, pub, s=7, color="0.45", zorder=2, label="dot measured in the PDF" if k == 0 else None)
            ax.scatter(xs[ok], pub[ok], s=40, facecolors="none", edgecolors="red", linewidths=0.8, zorder=3,
                       label="reproduced (within 0.0005)" if k == 0 else None)
            ax.scatter(xs[~ok], pub[~ok], s=40, facecolors="none", edgecolors="0.6", linewidths=0.8, zorder=3)
            ax.scatter(xs, gen, s=14, marker="+", color="black", linewidths=0.6, zorder=4,
                       label="generated value" if k == 0 else None)
        d1, d2, f1, f2 = LABEL[prot]
        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"{GROUPS[0]}\n{d1}\n{f1}", f"{GROUPS[1]}\n{d2}\n{f2}"], fontsize=8.5)
        ax.set_xlim(-0.6, 1.6)
        ax.set_title(prot, fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("NPX (Z-score)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.905), ncol=3, fontsize=8.5, frameon=False)
    fig.suptitle(f"Figure 5A replotted from the dot positions measured in the PDF: {n_rep} of {len(cmp_rows)} dots "
                 f"reproduced by NumPy np.random.seed(42); np.random.normal()\n"
                 f"largest |published - generated| = {worst:.5f} Z-score; horizontal positions as measured "
                 f"(the published figure is CC BY-NC-ND 4.0 and is not reproduced here)", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    out = HERE / "overlays" / "figure_5_overlay.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"wrote {out.relative_to(HERE)}: {n_rep} of {len(cmp_rows)} dots reproduced")


def local_overlay(pts, cmp_rows, ticks):
    """Overlay on the published crop; kept under sources/ (not committed, ND licence)."""
    if not PDF.exists():
        print("no PDF in sources/: local overlay on the published figure skipped")
        return
    import fitz  # PyMuPDF
    zoom = 6
    page = fitz.open(str(PDF))[5]
    pix = page.get_pixmap(clip=fitz.Rect(*CROP), matrix=fitz.Matrix(zoom, zoom))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3]
    cal = {}
    for prot, tk in ticks.items():
        y = np.array([t[0] for t in tk])
        v = np.array([t[1] for t in tk])
        b, a = np.polyfit(v, y, 1)              # y_pt = a + b * value
        cal[prot] = (a, b)
    fig, axes = plt.subplots(2, 1, figsize=(img.shape[1] / 200, 2 * img.shape[0] / 200 + 0.8))
    n_rep = 0
    for ax in axes:
        ax.imshow(img)
        ax.axis("off")
    for r in cmp_rows:
        p = pts[(r["protein"], r["group"], r["dot"])]
        a, b = cal[r["protein"]]
        x = (float(p["x_pt"]) - CROP[0]) * zoom
        y = (float(p["y_pt"]) - CROP[1]) * zoom
        yg = (a + b * float(r["generated"]) - CROP[1]) * zoom
        ok = abs(float(r["published"]) - float(r["generated"])) <= TOL
        n_rep += ok
        axes[1].scatter([x], [y], s=28, facecolors="none", edgecolors="red" if ok else "0.6", linewidths=0.6)
        axes[1].scatter([x], [yg], s=10, marker="+", color="black", linewidths=0.4)
    axes[0].set_title("Figure 5A as published")
    axes[1].set_title(f"Figure 5A: {n_rep} of {len(cmp_rows)} dots reproduced by NumPy np.random.seed(42); np.random.normal()")
    fig.tight_layout()
    out = HERE / "sources" / "overlays_local" / "figure_5_overlay_on_pdf.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"wrote {out.relative_to(HERE)} (local only, not committed)")


def main():
    pts, cmp_rows, ticks = load()
    replot(pts, cmp_rows, ticks)
    local_overlay(pts, cmp_rows, ticks)


if __name__ == "__main__":
    main()
