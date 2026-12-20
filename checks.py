"""Consistency checks on the Figure 5A dots that need no random-number generator.

Reads the CSV files written by extract_figure_points.py (the dot heights in NPX Z-score, the
dashed lines inside the violins, and the Figure 3D/E dots) and prints numbered observations.

Run:  python checks.py      (needs numpy and scipy)
"""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "NPJ-Parkinsons-Disease-2026-PMC13816901-10.1038--s41531-026-01536-z-plasma-panel-violin-dots.csv"
PROTEINS = ["FAM3B", "ACTA2", "ATL3", "PEBP4", "BTNL10P"]
G1, G2 = "Subtype 1", "Subtype 2"
N_COHORT = 114                 # Methods: "All participants included in the current analysis (N = 114)"
FIG3G = {G1: (32, 7), G2: (32, 7)}   # Figure 3G cells as printed (Body-first, Brain-first)
PANEL_AUC = 0.867              # Results: mean cross-validated AUC of the 5-protein panel


def main():
    vals = defaultdict(list)
    for r in csv.DictReader(open(DATA, encoding="utf-8")):
        vals[(r["protein"], r["group"])].append(float(r["npx_z"]))
    vals = {k: np.array(v) for k, v in vals.items()}
    lines = defaultdict(list)
    for r in csv.DictReader(open(HERE / "violin_lines.csv", encoding="utf-8")):
        lines[(r["protein"], r["group"])].append(float(r["npx_z"]))
    fig3 = defaultdict(int)
    for r in csv.DictReader(open(HERE / "fig3de_dots.csv", encoding="utf-8")):
        fig3[(r["panel"], r["group"])] += 1

    print("1. Dots per violin.")
    sizes = sorted({len(v) for v in vals.values()})
    print(f"   Figure 5A: {len(vals)} violins, {sum(len(v) for v in vals.values())} dots, {sizes} per violin; "
          f"one protein = {len(vals[(PROTEINS[0], G1)])} + {len(vals[(PROTEINS[0], G2)])} = "
          f"{len(vals[(PROTEINS[0], G1)]) + len(vals[(PROTEINS[0], G2)])} dots (Methods: N = {N_COHORT}).")
    print("   Figure 3D/E (same two subtypes): " + ", ".join(f"{p} {g}: {n}" for (p, g), n in fig3.items())
          + f"; Figure 3G cells: {G1} {FIG3G[G1][0]} + {FIG3G[G1][1]} = {sum(FIG3G[G1])}, "
          f"{G2} {FIG3G[G2][0]} + {FIG3G[G2][1]} = {sum(FIG3G[G2])} patients.")

    print("\n2. The dashed lines inside each violin are the quartiles of its plotted dots "
          "(np.percentile, linear interpolation).")
    worst = 0.0
    for key in vals:
        drawn = sorted(lines[key])
        q = np.percentile(vals[key], [25, 50, 75])
        worst = max(worst, float(np.abs(np.array(drawn) - q).max()))
    print(f"   30 lines in 10 violins; largest |line - quartile of the dots| = {worst:.5f} Z-score.")

    print("\n3. Mean and SD of each violin's dots (the values are labelled 'NPX (Z-score)').")
    for p in PROTEINS:
        a, b = vals[(p, G1)], vals[(p, G2)]
        both = np.concatenate([a, b])
        print(f"   {p:8s} {G1}: mean {a.mean():+.3f}, SD {a.std(ddof=1):.3f}; {G2}: mean {b.mean():+.3f}, "
              f"SD {b.std(ddof=1):.3f}; all {len(both)}: mean {both.mean():+.3f}, SD {both.std(ddof=1):.3f}")
    print("   The Methods say the values were 'Z-score standardized'; a Z-score taken over the "
          "114 patients would give mean 0 and SD 1 for each protein.")

    print("\n4. Subtype 1 vs Subtype 2 tests on the plotted dots (Figure 5A prints 'P < 0.0001' for each).")
    for p in PROTEINS:
        a, b = vals[(p, G1)], vals[(p, G2)]
        t = stats.ttest_ind(a, b, equal_var=False)
        u = stats.mannwhitneyu(a, b, alternative="two-sided")
        print(f"   {p:8s} Welch t = {t.statistic:+.2f}, P = {t.pvalue:.1e}; Mann-Whitney P = {u.pvalue:.1e}")

    print(f"\n5. How well each protein alone separates the subtypes in the plotted dots "
          f"(AUC = U / (n1 n2)), against the 5-protein panel's reported cross-validated AUC of {PANEL_AUC}.")
    for p in PROTEINS:
        a, b = vals[(p, G1)], vals[(p, G2)]
        u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
        auc = u / (len(a) * len(b))
        print(f"   {p:8s} AUC {max(auc, 1 - auc):.3f}")


if __name__ == "__main__":
    main()
