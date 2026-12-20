"""Regenerate the 570 dots of Figure 5A from NumPy's np.random.seed(42) and compare every one.

Paper: Zuo, Li, Chen and Saris, "Decoding the clinical masking effect in SAA-positive Parkinson's
disease: from central mechanistic dichotomy to a peripheral diagnostic panel", npj Parkinson's
Disease 12:318 (2026). https://doi.org/10.1038/s41531-026-01536-z

The values are the heights (NPX Z-score) of the per-patient dots in the ten violins of Figure 5A,
read from the vector graphics of the article PDF by extract_figure_points.py and written to the
CSV next to this script. The recipe:

    np.random.seed(42)
    for each protein (FAM3B, ACTA2, ATL3, PEBP4, BTNL10P):
        Subtype 1 = np.random.normal(mean_1, sd, 57)
        Subtype 2 = np.random.normal(mean_2, sd, 57)       # draws 0-569
    then, for each of the ten violins in the same order:
        horizontal offset = np.random.uniform(-0.1, 0.1, 57)   # draws 570-1139 (dot jitter)

A dot position in a PDF has no printed digits. The comparison therefore uses a tolerance of
TOL = 0.0005 in axis units (Z-score, or category widths for the horizontal offset): at most
0.019 pt on the page, under 1.5% of the 1.27 pt dot diameter. The means and SDs are not fitted
here: they are the 1- or 2-decimal values a least-squares fit of the dots comes within 0.0001 of.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "NPJ-Parkinsons-Disease-2026-PMC13816901-10.1038--s41531-026-01536-z-plasma-panel-violin-dots.csv"
TOL = 0.0005
N = 57
# protein: (Subtype 1 mean, Subtype 2 mean, SD shared by both subtypes)
RECIPE = {
    "FAM3B": (0.8, -0.5, 0.4),
    "ACTA2": (0.6, -0.4, 0.3),
    "ATL3": (-0.6, 0.7, 0.35),
    "PEBP4": (-0.4, 0.5, 0.3),
    "BTNL10P": (0.5, -0.3, 0.4),
}
GROUPS = ("Subtype 1", "Subtype 2")


def main():
    np.random.seed(42)
    values, offsets, first = {}, {}, {}
    pos = 0
    for prot, (m1, m2, sd) in RECIPE.items():
        for grp, mean in zip(GROUPS, (m1, m2)):
            first[(prot, grp)] = pos
            values[(prot, grp)] = np.random.normal(mean, sd, N)
            pos += N
    jitter_first = {}
    for prot in RECIPE:
        for grp in GROUPS:
            jitter_first[(prot, grp)] = pos
            offsets[(prot, grp)] = np.random.uniform(-0.1, 0.1, N)
            pos += N

    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    out, n_ok, n_x_ok, worst, worst_x = [], 0, 0, 0.0, 0.0
    per_prot = {p: [0, 0] for p in RECIPE}
    for r in rows:
        key = (r["protein"], r["group"])
        k = int(r["dot"]) - 1
        pub, gen = float(r["npx_z"]), float(values[key][k])
        pub_x, gen_x = float(r["x_offset"]), float(offsets[key][k])
        d, dx = pub - gen, pub_x - gen_x
        n_ok += abs(d) <= TOL
        n_x_ok += abs(dx) <= TOL
        per_prot[r["protein"]][0] += abs(d) <= TOL
        per_prot[r["protein"]][1] += 1
        worst, worst_x = max(worst, abs(d)), max(worst_x, abs(dx))
        out.append({"protein": r["protein"], "group": r["group"], "dot": r["dot"], "y_pt": r["y_pt"],
                    "stream_position": first[key] + k,
                    "published": r["npx_z"], "generated": repr(gen), "diff": "0" if d == 0 else f"{d:.2e}",
                    "x_stream_position": jitter_first[key] + k,
                    "x_offset_published": r["x_offset"], "x_offset_generated": repr(gen_x),
                    "x_offset_diff": "0" if dx == 0 else f"{dx:.2e}"})

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    for prot, (m1, m2, sd) in RECIPE.items():
        a, n = per_prot[prot]
        print(f"{prot:8s} Subtype 1 = normal({m1}, {sd}), Subtype 2 = normal({m2}, {sd}): "
              f"{a} of {n} dots within {TOL}")
    print(f"largest |published - generated|: {worst:.6f} Z-score (heights), "
          f"{worst_x:.6f} category widths (horizontal jitter)")
    print(f"horizontal jitter: {n_x_ok} of {len(rows)} dot offsets equal np.random.uniform(-0.1, 0.1) "
          f"draws 570-1139 within {TOL}")
    print(f"\n{n_ok} of {len(rows)} Figure 5A dot heights (NPX Z-score) within {TOL} of "
          f"np.random.seed(42) normal draws 0-569")
    sys.exit(0 if n_ok == len(rows) == 570 and n_x_ok == len(rows) else 1)


if __name__ == "__main__":
    main()
