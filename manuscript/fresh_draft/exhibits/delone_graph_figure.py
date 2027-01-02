"""Figure: the Delone-sort graph with blind faces coloured, and the Delone sorts of one Bravais type
enclosed together in a thin box, and the equality links (symmetry raised by two classes of
Selling parameters becoming equal) drawn dotted. Reads delone_graph.json, delone_bravais.json
and delone_equality_edges.json."""
import json
import pathlib
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

here = pathlib.Path(__file__).parent
plt.rcParams.update({"font.size": 9, "legend.handlelength": 2.2, "axes.titlesize": 9, "axes.titlelocation": "left",
                     "legend.fontsize": 8, "savefig.dpi": 400, "savefig.bbox": "tight"})
d = json.load(open(here / "delone_graph.json"))
brav = json.load(open(here / "delone_bravais.json"))  # computed by delone_bravais.py
eq = json.load(open(here / "delone_equality_edges.json"))  # computed by delone_equality_edges.py
orders = [48, 24, 16, 12, 8, 4, 2]
family = {48: "cubic", 24: "hexagonal", 16: "tetragonal", 12: "rhombohedral", 8: "orthorhombic", 4: "monoclinic", 2: "triclinic"}
ygap = {48: 0, 24: -1, 16: -2, 12: -3, 8: -4, 4: -5.1, 2: -6.4}
pos = {}
for o in orders:
    # sorts of one Bravais type sit next to each other, so that one box can enclose them
    ss = sorted([s for s in d["sorts"] if s["order"] == o], key=lambda s: (brav[s["name"]]["bravais"], s["name"]))
    for i, s in enumerate(ss):
        pos[s["name"]] = ((i - (len(ss) - 1) / 2) * 1.35, ygap[o])
BLIND, RAISE, EQUAL = "#C0392B", "#8A8A8A", "#2E6DA4"
fig, ax = plt.subplots(figsize=(7.2, 7.0))
for (a, b, kind), m in Counter((e["from"], e["to"], e["kind"]) for e in d["edges"]).items():
    (x0, y0), (x1, y1) = pos[a], pos[b]
    if kind == "blind":
        dx = x1 - x0
        dip = 0.16 + 0.07 * abs(dx)
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color=BLIND, lw=1.1 + 0.4 * (m - 1), ls=(0, (4, 2)),
                                    shrinkA=14, shrinkB=14, connectionstyle=f"arc3,rad={2 * dip / dx}", mutation_scale=10), zorder=3)
        if m > 1:
            ax.text((x0 + x1) / 2, y0 - dip - 0.05, f"×{m}", color=BLIND, ha="center", va="top", fontsize=9, zorder=5,
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.5))
    else:
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color=RAISE, lw=0.8, shrinkA=14, shrinkB=14, mutation_scale=8), zorder=2)
for (a, b), m in Counter((e["from"], e["to"]) for e in eq).items():
    ax.annotate("", xy=pos[b], xytext=pos[a],
                arrowprops=dict(arrowstyle="-|>", color=EQUAL, lw=0.9, ls=(0, (1, 1.5)), shrinkA=14, shrinkB=14,
                                connectionstyle="arc3,rad=0.18", mutation_scale=8), zorder=2)
    if m > 1:
        (x0, y0), (x1, y1) = pos[a], pos[b]
        ax.text(0.72 * x0 + 0.28 * x1 + 0.12 * (y1 - y0), 0.72 * y0 + 0.28 * y1 - 0.12 * (x1 - x0), f"×{m}", color=EQUAL,
                ha="center", va="center", fontsize=7, zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=0.3))
nblind = Counter(e["from"] for e in d["edges"] if e["kind"] == "blind")
for s in d["sorts"]:
    x, y = pos[s["name"]]
    hot = nblind.get(s["name"], 0) > 0
    ax.scatter([x], [y], s=760, facecolor="#F6D5D1" if hot else "white", edgecolor=BLIND if hot else "#333333", lw=1.4 if hot else 0.9, zorder=4)
    ax.text(x, y + 0.08, brav[s["name"]]["bravais"], ha="center", va="center", fontsize=9, zorder=6)
    ax.text(x, y - 0.13, s["name"].replace("S", ""), ha="center", va="center", fontsize=8, color="#555555", zorder=6)
groups = {}
for s in d["sorts"]:
    groups.setdefault(brav[s["name"]]["bravais"], []).append(s["name"])
for bt, members in groups.items():
    if len(members) < 2:
        continue
    xs = [pos[m][0] for m in members]; y = pos[members[0]][1]
    ax.add_patch(FancyBboxPatch((min(xs) - 0.42, y - 0.38), max(xs) - min(xs) + 0.84, 0.76,
                                boxstyle="round,pad=0,rounding_size=0.3", fill=False, lw=0.7, ec="#333333", zorder=1))
for o in orders:
    ax.text(-4.6, ygap[o], f"{family[o]}\n|H| = {o}", ha="right", va="center", fontsize=9)
ax.set_xlim(-4.7, 4.2); ax.set_ylim(-7.4, 0.5); ax.axis("off")
ax.set_title("Boundaries that keep the symmetry join Delone sorts of one Bravais type")
handles = [Line2D([], [], color=RAISE, lw=0.9, label="boundary where the symmetry rises (Le Page sees it)"),
           Line2D([], [], color=EQUAL, lw=1.0, ls=(0, (1, 1.5)), label="two lengths become equal and the symmetry rises (Le Page sees it; ×n: n ways)"),
           Line2D([], [], color=BLIND, lw=1.6, ls=(0, (4, 2)), label="boundary where the symmetry stays the same and the reduced cell changes (×n: n boundaries)"),
           Line2D([], [], marker="o", ls="", markersize=11, markerfacecolor="#F6D5D1", markeredgecolor=BLIND, label="sort with at least one such boundary"),
           Line2D([], [], color="#333333", lw=0.7, label="box: Delone sorts of one Bravais type")]
fig.legend(handles=handles, loc="lower center", ncols=1, frameon=False, bbox_to_anchor=(0.5, -0.04))
# Shows: Delone-sort graph: 24 sorts by symmetry order; grey boundaries where symmetry rises, red where it stays, dotted blue equal-length links; one Bravais type per box. Red boundaries stay inside aP, mC, oI.
# Changed: wording only; coined terms replaced by plain descriptions.
# Changed: dotted equality links added (two classes of Selling parameters set equal).
# Methods:
# 1. The 24 Delone sorts of the Selling-reduced primitive cell, enumerated from scratch, each with its lattice symmetry order by exact enumeration.
# 2. Faces: one class of Selling parameters set to zero; a face is raising if its symmetry order is larger, blind if equal.
# 3. Bravais type of each sort from its lattice symmetry and centring (delone_bravais.py).
# 4. Equality links: two nonzero classes merged; a link where the generic symmetry order rises (delone_equality_edges.py).
# 5. Sorts of one Bravais type placed side by side and enclosed in one box.
fig.savefig(here / "delone_graph.png")
