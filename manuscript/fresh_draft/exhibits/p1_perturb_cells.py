"""Every P1 (Niggli) cell from the perturbation run, saved for plotting.

Same construction as p1_perturb_niggli.py, with its own seeded draws, at p = 1%:
2C90, 2IVU and 1GHX, 200 perturbations each; each P1 cell is stored with its Niggli type
(I: all angles acute, II: all obtuse) and its reindexing operator: O = N0^-1 N, the
P1 axes of the perturbed cell in terms of the Niggli axes of the unperturbed cell (both
from the same primitive basis, so O is integer). O and -O are one indexing in P1 (Friedel),
so O is stored up to sign. Kind: "same" (O = +-I), "lattice symmetry" (O keeps the
unperturbed metric: the crystal's twofold, which Le Page sees), or "blind" (it does not).
Output: p1_perturb_cells.csv.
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


def canon(O):
    O = np.rint(O).astype(int)
    flat = O.ravel()
    first = flat[np.nonzero(flat)[0][0]]
    return O if first > 0 else -O


rows = []
for name, cell in CELLS.items():
    P = cart(*cell) @ C
    G0 = P.T @ P
    red0, N0 = niggli_reduce(*params(G0))
    N0 = np.array(N0, float)
    Gr0 = N0.T @ G0 @ N0
    for k in range(200):
        X = rng.normal(size=(3, 3)); X = (X + X.T) / 2; X -= np.trace(X) / 3 * np.eye(3)
        X *= P_PCT / np.linalg.norm(X)
        Gp = P.T @ expm(X) @ P
        red, N = niggli_reduce(*params(Gp))
        kind = "I" if max(red[3:]) < 90 else ("II" if min(red[3:]) >= 90 else "mixed")
        O = canon(np.linalg.solve(N0, np.array(N, float)))
        if np.array_equal(O, np.eye(3, dtype=int)):
            op_kind = "same"
        elif np.allclose(O.T @ Gr0 @ O, Gr0, rtol=1e-6, atol=1e-6 * Gr0.max()):
            op_kind = "lattice symmetry"
        else:
            op_kind = "blind"
        rows.append([name, k, *[round(x, 4) for x in red], kind, str(O.tolist()).replace(" ", ""), op_kind])
with open(here / "p1_perturb_cells.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pdb_id", "draw", "a", "b", "c", "alpha", "beta", "gamma", "niggli_type", "operator", "operator_kind"])
    w.writerows(rows)
