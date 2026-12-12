"""
Compares your results with published data and does the mesh check.

1. Fill in results/my_results.csv by hand as you finish each run
   (copy the numbers that analyse_forces.py prints). Columns:

       Re,mesh,cells,St,Cd
       20,medium,52000,,2.08
       100,coarse,30000,0.162,1.36
       100,medium,52000,0.165,1.34
       ...

   Leave St empty for the steady cases (Re 20 and 40).

2. Run:   python analysis/compare_results.py

It prints a comparison table and the mesh check, and saves
results/st_vs_re.png and results/cd_vs_re.png.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def st_williamson(re):
    """Williamson (1988) curve fit for St vs Re, valid for about 49 < Re < 178."""
    return -3.3265 / re + 0.1816 + 1.6e-4 * re


def main(results_csv=ROOT / "results" / "my_results.csv"):
    mine = pd.read_csv(results_csv)
    ref = pd.read_csv(ROOT / "analysis" / "reference_data.csv", comment="#")

    # ---- mesh check: how much do the answers change when the mesh gets finer? ----
    print("Mesh check")
    for re_number, group in mine.groupby("Re"):
        if len(group) < 2:
            continue
        group = group.sort_values("cells")
        print(f"  Re = {re_number:g}")
        print(group[["mesh", "cells", "St", "Cd"]].to_string(index=False))
        finest, previous = group.iloc[-1], group.iloc[-2]
        for q in ("St", "Cd"):
            if pd.notna(finest[q]) and pd.notna(previous[q]):
                change = 100 * abs(finest[q] - previous[q]) / abs(finest[q])
                verdict = "good, mesh is fine enough" if change < 2 else "still changing, refine more"
                print(f"    {q} changed by {change:.2f} % between the two finest meshes ({verdict})")

    # for the comparison, use the finest mesh at each Re
    best = mine.sort_values("cells").groupby("Re", as_index=False).last()

    # ---- table ----
    print("\nComparison with published values")
    print(f"{'Re':>5} {'St (mine)':>10} {'St (lit.)':>10} {'Cd (mine)':>10} {'Cd (lit.)':>10}")
    for _, row in best.iterrows():
        st_lit = ref[(ref.Re == row.Re) & (ref.quantity == "St")].value
        cd_lit = ref[(ref.Re == row.Re) & (ref.quantity == "Cd")].value
        st_lit = f"{st_lit.mean():.3f}" if len(st_lit) else "-"
        cd_lit = f"{cd_lit.mean():.3f}" if len(cd_lit) else "-"
        st_mine = f"{row.St:.3f}" if pd.notna(row.St) else "steady"
        print(f"{row.Re:5.0f} {st_mine:>10} {st_lit:>10} {row.Cd:10.3f} {cd_lit:>10}")

    # ---- plots ----
    fig, ax = plt.subplots(figsize=(6, 4))
    re_fit = np.linspace(50, 180, 100)
    ax.plot(re_fit, st_williamson(re_fit), "k-", lw=1, label="Williamson (1988) curve fit")
    r = ref[ref.quantity == "St"]
    ax.plot(r.Re, r.value, "s", mfc="none", color="0.4", label="published values")
    s = best[best.St.notna()]
    ax.plot(s.Re, s.St, "o", color="tab:red", ms=8, label="my Fluent results")
    ax.set_xlabel("Reynolds number Re")
    ax.set_ylabel("Strouhal number St = fD/U")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "st_vs_re.png", dpi=150)

    fig, ax = plt.subplots(figsize=(6, 4))
    r = ref[ref.quantity == "Cd"]
    ax.plot(r.Re, r.value, "s", mfc="none", color="0.4", label="published values")
    ax.plot(best.Re, best.Cd, "o-", color="tab:blue", ms=8, label="my Fluent results")
    ax.set_xlabel("Reynolds number Re")
    ax.set_ylabel("mean drag coefficient Cd")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "cd_vs_re.png", dpi=150)
    print("\nplots saved to results/st_vs_re.png and results/cd_vs_re.png")


if __name__ == "__main__":
    main()
