"""Figure 1: a C2 crystal form (2IVU) simulated as a serial series in P1.

Panel a: the 200 perturbed P1 Niggli cells, marked by the true operator that
relates each to the reference indexing. Panel b: the same cells after the
twofold is assigned and each cell is brought to the reference C 1 2 1 setting.

Inputs: p1_perturb_cells.csv and p1_to_c2_cells.csv (same folder).
Usage: python figure1_2ivu.py <output.png>
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
LABELS = {
    "[[1,0,0],[0,1,0],[0,0,1]]": ("a, b, c (same cell)", "o"),
    "[[0,1,0],[1,0,0],[0,0,1]]": ("b, a, c (lattice twofold)", "s"),
    "[[1,0,0],[0,1,0],[0,0,-1]]": ("a, b, \u2212c (across the boundary)", "^"),
    "[[0,1,0],[1,0,0],[0,0,-1]]": ("b, a, \u2212c (both)", "D"),
}
COLORS = ["#4C72B0", "#8FA8CF", "#C44E52", "#E3A0A2"]


def load(pdb="2IVU"):
    p1 = pd.read_csv(HERE / "p1_perturb_cells.csv")
    c2 = pd.read_csv(HERE / "p1_to_c2_cells.csv")
    p1 = p1[p1.pdb_id == pdb]
    c2 = c2[c2.pdb_id == pdb]
    return p1.merge(c2[["draw", "a_sym", "beta_sym"]], on="draw")


def draw(df, out, style=None):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.08, 2.9), layout="constrained")
    for (op, (lab, mk)), col in zip(LABELS.items(), COLORS):
        s = df[df.operator == op]
        kw = dict(s=10, marker=mk, color=col, edgecolors="none", alpha=0.8,
                  label=f"{lab}, n = {len(s)}")
        ax1.scatter(s.gamma, s.alpha, **kw)
        ax2.scatter(s.a_sym, s.beta_sym, **{**kw, "label": None})
    ax1.set_xlabel("\u03b3 of the P1 Niggli cell (\u00b0)")
    ax1.set_ylabel("\u03b1 of the P1 Niggli cell (\u00b0)")
    ax1.set_title("In P1: two Niggli clusters")
    ax2.set_xlabel("a in C 1 2 1 (\u00c5)")
    ax2.set_ylabel("\u03b2 in C 1 2 1 (\u00b0)")
    ax2.set_title("After 2/m is assigned: one cluster")
    for ax in (ax1, ax2):
        ax.margins(0.06)
    if style:
        style["panel_letter"](ax1, "a")
        style["panel_letter"](ax2, "b")
    fig.legend(loc="outside lower center", ncols=2, title="True operator to the reference indexing")
    fig.savefig(out)
    return fig


if __name__ == "__main__":
    draw(load(), sys.argv[1] if len(sys.argv) > 1 else "figure1.png")
