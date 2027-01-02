"""Figure 1: a real C2 crystal across a blind face.

Representative cell: PDB 2C90 (C 1 2 1, 70.30 x 71.54 x 72.35 A, beta 100.41 deg), the
entry of figure1_candidates.csv nearest the median face distance of that list (2.85%).
Its nearest blind face is crossed along a straight path in the Selling parameters: the
face class goes from +p (t = 1, the deposited cell) through 0 (t = 0, the face) to -p
(t = -1, the mirrored cell, a crystal of the same form on the far side).

  a: angles of the Niggli-reduced cell along the path (a jump at the face);
  b: order of the group Le Page's twofolds generate at 3 deg (no change at the face);
  c: share of the true operators between the two end cells that each method returns
     (exact enumeration; Le Page at 3 deg; the cosym coset method at 2%, 2 deg and at
     5%, 5 deg), read from c2_method_outcomes.csv.
"""
import contextlib
import csv
import io
import pathlib
import sys
import numpy as np
import matplotlib.pyplot as plt

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here.parents[2] / "agentsg" / "src"))
from agentsg.cell.reduction import niggli_reduce

_g = {"__file__": str(here / "delone_graph.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
globals().update({k: v for k, v in _g.items() if not k.startswith("__")})
src3 = (here / "c5_triclinic_case.py").read_text()
exec(src3[src3.index("# ------------------------------------------------ Le Page twofold search"): src3.index("G_face = metric(")])

PDB, CELL = "2C90", (70.299, 71.538, 72.354, 90.0, 100.41, 90.0)


def conorms_of(G):
    S = SB @ G @ SB.T
    return np.array([-S[i, j] for i, j in EDGES])


def cell_of(G):
    a, b, c = np.sqrt(np.diag(G))
    return (a, b, c, np.degrees(np.arccos(G[1, 2] / (b * c))),
            np.degrees(np.arccos(G[0, 2] / (a * c))), np.degrees(np.arccos(G[0, 1] / (a * b))))


def price(G1, G2):
    return float(prices(np.eye(3, dtype=int)[None], G1, G2)[0])


B0 = selling_reduce(centred(cart(*CELL), [(0.5, 0.5, 0.0)]).copy())
GA = B0.T @ B0
p = conorms_of(GA)
h = len(within(GA, GA, 1e-6))
best = None
for k in range(6):
    cl = [m for m in range(6) if abs(p[m] - p[k]) <= 1e-5 * p.max()]
    if p[k] <= 1e-6 * p.max():
        continue
    q = p.copy(); q[cl] = 0
    Gf = metric_from_conorms(q)
    if np.linalg.eigvalsh(Gf).min() <= 0 or len(within(Gf, Gf, 1e-6)) != h:
        continue
    d = price(GA, Gf)
    if best is None or d < best[0]:
        best = (d, cl)
d_face, cl = best

ts = np.linspace(1, -1, 81)
angles, orders = [], []
for t in ts:
    q = p.copy(); q[cl] = t * p[cl]
    G = metric_from_conorms(q)
    red, _ = niggli_reduce(*cell_of(G))
    angles.append(red[3:])
    orders.append(len(lepage_group(G, 3.0)))
angles = np.array(angles)

row = next(r for r in csv.DictReader(open(here / "c2_method_outcomes.csv")) if r["pdb_id"] == PDB)
T = int(row["true_operators"])
src = json_row = None
vrow = next(r for r in csv.DictReader(open(here / "c2_blind_face_verify.csv")) if r["pdb_id"] == PDB)
share = {
    "exact": 1.0,
    "Le Page\n3°": int(vrow["lepage_3deg_found"]) / T,
    "cosym\n2%": int(vrow["cosym_2pct_2deg_found_cosets"]) / (T // 2),
    "cosym\n5%": int(vrow["cosym_5pct_5deg_found_cosets"]) / (T // 2),
}

fig, axs = plt.subplots(1, 3, figsize=(6.9, 2.5), layout="constrained",
                        gridspec_kw=dict(width_ratios=[1.2, 1.0, 1.1]))
ax = axs[0]
ax.plot(ts, angles[:, 0], color="#1f4e79", ls="-", lw=1.4, label="α = β")
ax.plot(ts, angles[:, 2], color="#1f4e79", ls=":", lw=1.4, label="γ")
assert np.allclose(angles[:, 0], angles[:, 1], atol=1e-6)
ax.axvline(0, color="#6B6B6B", lw=0.8)
ax.set_xlim(1.05, -1.05)
ax.set_xlabel("position across the face, t")
ax.set_ylabel("reduced-cell angle (°)")
ax.legend(loc="lower left", frameon=False, ncols=1)
ax.set_title("Reduced cell jumps at the face", loc="left")

ax = axs[1]
ax.plot(ts, orders, color="#1f4e79", lw=1.4)
ax.axvline(0, color="#6B6B6B", lw=0.8)
ax.set_xlim(1.05, -1.05)
ax.set_ylim(0, 8.5)
ax.set_yticks([0, 2, 4, 6, 8])
ax.set_xlabel("position across the face, t")
ax.set_ylabel("Le Page group order, 3°")
ax.set_title("Le Page sees no change", loc="left")

ax = axs[2]
names = list(share)
vals = [share[n] for n in names]
cols = ["#1f4e79"] + ["#9AA5B1"] * 3
ax.bar(range(len(names)), vals, color=cols, width=0.6)
for i, v in enumerate(vals):
    ax.text(i, v + 0.03, f"{v:.0%}" if v > 0 else "0%", ha="center", va="bottom", fontsize=7)
ax.set_xticks(range(len(names)), names)
ax.set_ylim(0, 1.15)
ax.set_yticks([0, 0.5, 1.0], ["0", "50", "100"])
ax.set_ylabel("true operators found (%)")
ax.set_title("Only the full list finds them", loc="left")

for a_, letter in zip(axs, "abc"):
    a_.text(-0.22, 1.08, letter, transform=a_.transAxes, fontweight="bold", va="bottom")

fig.savefig(here / "figure1.png", dpi=400, bbox_inches="tight")
print(f"{PDB}: face distance {100 * d_face:.2f}%, face class size {len(cl)}, true operators {T}, shares {vals}")
