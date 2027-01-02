"""Reindexing a P1 frame onto an assigned C2 target: does group theory suffice?

Target: a deposited C2 form, its symmetry assigned (reference C 1 2 1 cell).
Frame: the same crystal, primitive metric perturbed by a random traceless strain of size p,
Niggli-reduced in P1 with no symmetry assigned.

Per frame, two routes are compared with the truth (the simulation knows the true map):
  group_only  compare the frame's Niggli cell with the target's Niggli cell, with the
              target's lattice group as the only freedom: right when the true map
              between the two Niggli cells lies in that group;
  transfer    find the twofold of the frame (agentsg lattice symmetry, Le Page at 3 deg,
              2% length gate), impose it, and build the frame's own conventional cell by
              the C 1 2 1 rule (a shortest in the centring class, c shortest completing
              the net basis, a.c <= 0, right-handed); right when the map from that cell to
              the target's cell, built by the same rule, lies in 2/m.
Crystals: the three of Figure 1 plus ten drawn from figure1_candidates.csv (seed 7).
Strain sizes p = 0.5%, 1%, 2%, 3%, 5%; 200 frames each.
Output: mixed_p1_c2.csv (one row per crystal and p).
Usage: python mixed_p1_c2.py
"""
import csv
import itertools
import pathlib
import sys

import numpy as np
from scipy.linalg import expm

here = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[2] / "agentsg" / "src"))
from agentsg.cell.reduction import niggli_reduce
from agentsg.lattice_symmetry import lattice_symmetry

C = np.array([[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]])   # conventional -> primitive
Ci = np.linalg.inv(C)
W2 = np.diag([-1.0, 1.0, -1.0])
TWO_M = [np.eye(3), -np.eye(3), W2, -W2]
TWO_M_PRIM = [Ci @ W @ C for W in TWO_M]
GRID = np.array(list(itertools.product(range(-4, 5), repeat=3)), float)


def cart(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    cx = np.cos(be); cy = (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    return np.array([[a, b * np.cos(ga), c * cx], [0, b * np.sin(ga), c * cy],
                     [0, 0, c * np.sqrt(1 - cx * cx - cy * cy)]])


def params(G):
    a, b, c = np.sqrt(np.diag(G))
    return (a, b, c, *np.degrees(np.arccos([G[1, 2] / (b * c), G[0, 2] / (a * c), G[0, 1] / (a * b)])))


def c121(G, M):
    """Conventional C 1 2 1 basis (columns, primitive coordinates) of metric G with twofold M."""
    Gs = (G + M.T @ G @ M) / 2                       # impose the twofold
    axis = [v for v in GRID if np.allclose(M @ v, v) and v.any()]
    b = min(axis, key=lambda v: v @ Gs @ v)
    net = [v for v in GRID if np.allclose(M @ v, -v) and v.any()]
    net.sort(key=lambda v: v @ Gs @ v)
    u = net[0]
    w = next(v for v in net if np.linalg.matrix_rank(np.stack([u, v])) == 2)
    # Gauss-reduced net basis (u, w): every net vector is i u + j w with integer i, j
    basis2 = np.stack([u, w], axis=1)

    def coords(v):
        return np.rint(np.linalg.lstsq(basis2, v, rcond=None)[0]).astype(int)

    def is_centring(k):
        return np.allclose((b + k) / 2, np.rint((b + k) / 2))

    klass = [v for v in net if is_centring(v)]
    if not klass:
        return None                                   # primitive about this twofold: not the mC twofold
    a = klass[0]                                      # net is sorted by length
    ia = coords(a)
    c = next(v for v in net if abs(ia[0] * coords(v)[1] - ia[1] * coords(v)[0]) == 1)
    if a @ Gs @ c > 0:
        c = -c
    V = np.stack([a, b, c], axis=1)
    if np.linalg.det(V) < 0:
        V[:, 1] *= -1
    return V


def run():
    cells = {"2C90": (70.299, 71.538, 72.354, 90.0, 100.41, 90.0),
             "2IVU": (71.409, 71.42, 78.834, 90.0, 101.23, 90.0),
             "1GHX": (72.3, 71.95, 72.96, 90.0, 101.54, 90.0)}
    with open(here / "figure1_candidates.csv") as f:
        cand = [r for r in csv.DictReader(f) if r["pdb_id"] not in cells]
    for r in np.random.default_rng(7).choice(len(cand), 10, replace=False):
        r = cand[r]
        cells[r["pdb_id"]] = tuple(float(r[k]) for k in ("a", "b", "c", "alpha", "beta", "gamma"))
    rng = np.random.default_rng(2027)
    out = []
    for name, cell in cells.items():
        P = cart(*cell) @ C
        G_ref = P.T @ P
        _, Nref = niggli_reduce(*params(G_ref))
        Nref = np.array(Nref, float)
        V_ref = c121(G_ref, Ci @ W2 @ C)
        for p in (0.005, 0.01, 0.02, 0.03, 0.05):
            n = group_ok = transfer_ok = no_twofold = extra = primitive = 0
            for _ in range(200):
                X = rng.normal(size=(3, 3)); X = (X + X.T) / 2; X -= np.trace(X) / 3 * np.eye(3)
                Gp = P.T @ expm(X * p / np.linalg.norm(X)) @ P
                _, N = niggli_reduce(*params(Gp))
                N = np.array(N, float)
                n += 1
                group_ok += any(np.allclose(N, W @ Nref, atol=1e-9) for W in TWO_M_PRIM)
                G = N.T @ Gp @ N
                ls = lattice_symmetry(tuple(params(G)), 3.0, 2.0)
                rots = [np.array([[float(x) for x in r] for r in op.W.rows]) for op in ls.operations]
                twos = [M for M in rots if abs(np.linalg.det(M) - 1) < 1e-9 and not np.allclose(M, np.eye(3))]
                if not twos:
                    no_twofold += 1
                    continue
                if len(twos) > 1:
                    extra += 1
                    continue
                Vf = c121(G, twos[0])
                if Vf is None:
                    primitive += 1
                    continue
                V = N @ Vf                               # frame's conventional cell, reference primitive coords
                T = np.linalg.solve(V_ref, V)
                transfer_ok += any(np.allclose(T, W, atol=1e-9) for W in TWO_M)
            out.append([name, p, n, group_ok, transfer_ok, no_twofold, extra, primitive])
            print(name, p, n, group_ok, transfer_ok, no_twofold, extra, primitive, flush=True)
    with open(here / "mixed_p1_c2.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pdb_id", "strain", "frames", "group_only_right", "transfer_right",
                    "no_twofold_found", "more_than_one_twofold", "twofold_gives_primitive_lattice"])
        w.writerows(out)


if __name__ == "__main__":
    run()
