"""Bring every perturbed P1 cell to the reference C 1 2 1 setting, using its twofold.

Input: the same draws as p1_perturb_cells.py (seed 2027, p = 1%; 2C90, 2IVU, 1GHX).
The reference setting is the deposited C2 cell of each crystal, with primitive metric
G_ref = C^T G_conv C. Per perturbed cell, in its own Niggli basis:
  1. the twofold M from agentsg's lattice symmetry (Le Page at 3 deg, 2% length gate);
  2. every operator R with d(R^T G R, G_ref) within the 3 deg band (exact enumeration)
     that carries M onto the reference twofold, R^-1 M R = C^-1 2_b C; the cheapest is kept;
  3. the conventional cell V^T G V with V = R C^-1, as measured, and symmetrised over 2/m
     (Reynolds average: alpha = gamma = 90 exactly);
  4. check against the truth, which the simulation knows: the perturbed Niggli basis is
     P N, so the true map to the reference primitive basis is N^-1. R agrees when
     R N is in 2/m (written in primitive coordinates).
Output: p1_to_c2_cells.csv.
"""
import contextlib
import csv
import io
import pathlib
import sys
import numpy as np
from scipy.linalg import expm

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here.parents[2] / "agentsg" / "src"))
from agentsg.cell.reduction import niggli_reduce
from agentsg.lattice_symmetry import lattice_symmetry

_g = {"__file__": str(here / "delone_graph.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
within, prices, DELTA = _g["within"], _g["prices"], _g["BANDS"][3.0]

C = np.array([[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]])
Ci = np.linalg.inv(C)
CELLS = {"2C90": (70.299, 71.538, 72.354, 90.0, 100.41, 90.0),
         "2IVU": (71.409, 71.42, 78.834, 90.0, 101.23, 90.0),
         "1GHX": (72.3, 71.95, 72.96, 90.0, 101.54, 90.0)}
P_PCT = 0.01
W2 = np.diag([-1.0, 1.0, -1.0])
TWO_M = [np.eye(3), -np.eye(3), W2, -W2]
TWO_M_PRIM = [Ci @ W @ C for W in TWO_M]      # 2/m written in primitive coordinates
W2_PRIM = Ci @ W2 @ C


def cart(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    cx = np.cos(be); cy = (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    return np.array([[a, b * np.cos(ga), c * cx], [0, b * np.sin(ga), c * cy],
                     [0, 0, c * np.sqrt(1 - cx * cx - cy * cy)]])


def params(G):
    a, b, c = np.sqrt(np.diag(G))
    return (a, b, c, *np.degrees(np.arccos([G[1, 2] / (b * c), G[0, 2] / (a * c), G[0, 1] / (a * b)])))


rng = np.random.default_rng(2027)
rows = []
for name, cell in CELLS.items():
    P = cart(*cell) @ C
    G_ref = P.T @ P
    for k in range(200):
        X = rng.normal(size=(3, 3)); X = (X + X.T) / 2; X -= np.trace(X) / 3 * np.eye(3)
        X *= P_PCT / np.linalg.norm(X)
        Gp = P.T @ expm(X) @ P
        red, N = niggli_reduce(*params(Gp))
        N = np.array(N, float)
        G = N.T @ Gp @ N
        ls = lattice_symmetry(tuple(params(G)), 3.0, 2.0)
        rots = [np.array([[float(x) for x in r] for r in op.W.rows]) for op in ls.operations]
        twos = [M for M in rots if abs(np.linalg.det(M) - 1) < 1e-9 and not np.allclose(M, np.eye(3))]
        if len(twos) != 1:
            rows.append([name, k, *[""] * 12, "", f"lattice symmetry order {ls.order}"])
            continue
        M = twos[0]
        cands = [R for R in within(G, G_ref, DELTA)
                 if np.allclose(np.linalg.inv(R) @ M @ R, W2_PRIM, atol=1e-9)]
        if not cands:
            rows.append([name, k, *[""] * 12, "", "no operator carries the twofold to b"])
            continue
        R = min(cands, key=lambda R: float(prices(R[None], G, G_ref)[0]))
        V = R @ Ci
        Gc = V.T @ G @ V
        Gs = sum(W.T @ Gc @ W for W in TWO_M) / 4
        agrees = any(np.allclose(R @ N, W, atol=1e-9) for W in TWO_M_PRIM)
        rows.append([name, k, *[round(x, 4) for x in params(Gc)], *[round(x, 4) for x in params(Gs)],
                     f"{100 * float(prices(R[None], G, G_ref)[0]):.3f}", "yes" if agrees else "no"])
with open(here / "p1_to_c2_cells.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pdb_id", "draw", "a", "b", "c", "alpha", "beta", "gamma",
                "a_sym", "b_sym", "c_sym", "alpha_sym", "beta_sym", "gamma_sym",
                "price_to_reference_pct", "agrees_with_truth"])
    w.writerows(rows)
