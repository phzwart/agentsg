"""Every P1 (Niggli) cell from the perturbation run, saved for plotting.

Same construction as p1_perturb_niggli.py, with its own seeded draws, at p = 1%:
2C90, 2IVU and 1GHX, 200 perturbations each; each P1 cell is stored with its Niggli type
(I: all angles acute, II: all obtuse). Output: p1_perturb_cells.csv.
"""
import csv
import pathlib
import sys
import numpy as np
from scipy.linalg import expm

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here.parents[2] / "agentsg" / "src"))
from agentsg.cell.reduction import niggli_reduce

C = np.array([[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]])
CELLS = {"2C90": (70.299, 71.538, 72.354, 90.0, 100.41, 90.0),
         "2IVU": (71.409, 71.42, 78.834, 90.0, 101.23, 90.0),
         "1GHX": (72.3, 71.95, 72.96, 90.0, 101.54, 90.0)}
P_PCT = 0.01
rng = np.random.default_rng(2027)


def cart(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    cx = np.cos(be); cy = (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    return np.array([[a, b * np.cos(ga), c * cx], [0, b * np.sin(ga), c * cy],
                     [0, 0, c * np.sqrt(1 - cx * cx - cy * cy)]])


def params(G):
    a, b, c = np.sqrt(np.diag(G))
    return (a, b, c, *np.degrees(np.arccos([G[1, 2] / (b * c), G[0, 2] / (a * c), G[0, 1] / (a * b)])))


rows = []
for name, cell in CELLS.items():
    P = cart(*cell) @ C
    for k in range(200):
        X = rng.normal(size=(3, 3)); X = (X + X.T) / 2; X -= np.trace(X) / 3 * np.eye(3)
        X *= P_PCT / np.linalg.norm(X)
        Gp = P.T @ expm(X) @ P
        red, _ = niggli_reduce(*params(Gp))
        kind = "I" if max(red[3:]) < 90 else ("II" if min(red[3:]) >= 90 else "mixed")
        rows.append([name, k, *[round(x, 4) for x in red], kind])
with open(here / "p1_perturb_cells.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pdb_id", "draw", "a", "b", "c", "alpha", "beta", "gamma", "niggli_type"])
    w.writerows(rows)
