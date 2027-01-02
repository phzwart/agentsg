"""Real C2 crystals that sit near a blind face: candidates for the introduction's hard case.

Source: the agentsg PDB cell snapshot (Zenodo 10.5281/zenodo.22986222), every entry in
space group 5 (C 1 2 1).

Per entry:
  1. primitive cell of the C-centred lattice, Selling-reduced;
  2. its conorms split into classes of equal value (exact equalities of the deposited
     mC cell, up to rounding); lattice symmetry order |H| by exact enumeration;
  3. for each class, the face cell with that class set to zero. The face is blind when
     its lattice symmetry order equals |H| (no symmetry gained), raising otherwise;
  4. face distance d = price(cell, face). A crystal of the same form with cell
     perturbed by about d across the face reduces to a different cell, with the
     operator between them costing about 2d;
  5. Le Page's twofolds at 3 deg on the reduced cell: the entry is kept only if Le Page
     finds no more than the mC symmetry (no spare near-twofold to reach a higher face).
Kept: blind face within d <= band / 2 (so the mirrored cell lies within the band), and
no spare Le Page twofold. Sorted by d.
"""
import contextlib
import io
import pathlib
import sys
import numpy as np
import duckdb

here = pathlib.Path(__file__).parent
_g = {"__file__": str(here / "delone_graph.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
globals().update({k: v for k, v in _g.items() if not k.startswith("__")})
src3 = (here / "c5_triclinic_case.py").read_text()
exec(src3[src3.index("# ------------------------------------------------ Le Page twofold search"): src3.index("G_face = metric(")])

DELTA = BANDS[3.0]
DB = here.parents[2] / "data" / "pdb_cells.duckdb"


def price(G1, G2):
    return float(prices(np.eye(3, dtype=int)[None], G1, G2)[0])


def conorms_of(G):
    S = SB @ G @ SB.T
    return np.array([-S[i, j] for i, j in EDGES])


def classes_of(p, rtol=1e-5):
    used, out = set(), []
    for k in np.argsort(p):
        if k in used:
            continue
        cl = [m for m in range(6) if m not in used and abs(p[m] - p[k]) <= rtol * max(p.max(), 1e-12)]
        used |= set(cl)
        out.append(cl)
    return out


def order(G):
    return len(within(G, G, 1e-6))


def primitive_reduced(cell):
    conv = cart(*cell)
    B = centred(conv, [(0.5, 0.5, 0.0)])
    B = selling_reduce(B.copy())
    return B.T @ B


con = duckdb.connect(str(DB), read_only=True)
rows = con.execute("select pdb_id, a, b, c, alpha, beta, gamma from cells where sg_number = 5" + (" limit " + sys.argv[1] if len(sys.argv) > 1 else "")).fetchall()
print(f"C2 entries: {len(rows)}; band {100 * DELTA:.1f}% (3 deg); keep blind faces within {100 * DELTA / 2:.1f}%")

kept, n_near_blind, n_sym_odd = [], 0, 0
for pdb, *cell in rows:
    try:
        G = primitive_reduced(cell)
    except Exception:
        continue
    if not np.all(np.isfinite(G)) or np.linalg.eigvalsh(G).min() <= 0:
        continue
    p = conorms_of(G)
    assert np.allclose(metric_from_conorms(p), G, rtol=1e-8, atol=1e-6 * G.max())
    near = []
    for cl in classes_of(p):
        if p[cl[0]] <= 1e-6 * p.max():
            continue  # a zero the sort already has, not a face to cross
        q = p.copy(); q[cl] = 0
        nz = [k for k in range(6) if q[k] > 0]
        if len(nz) < 3 or not connected(nz):
            continue
        Gf = metric_from_conorms(q)
        if np.linalg.eigvalsh(Gf).min() <= 0:
            continue
        try:
            d = price(G, Gf)
        except np.linalg.LinAlgError:
            continue
        if not np.isfinite(d):
            continue
        if d <= DELTA / 2:
            near.append((d, cl, Gf))
    if not near:
        continue
    h = order(G)
    if h != 4:
        n_sym_odd += 1
    blind = [(d, cl) for d, cl, Gf in near if order(Gf) == h]
    if not blind:
        continue
    n_near_blind += 1
    lp = len(lepage_group(G, 3.0))
    if lp > h:
        continue
    d, cl = min(blind)
    kept.append((d, pdb, tuple(round(x, 3) for x in cell), len(cl), h, lp))

kept.sort()
print(f"near a blind face: {n_near_blind}; of these with no spare Le Page twofold at 3 deg: {len(kept)}")
print(f"entries whose lattice order is not 4 (higher metric symmetry): {n_sym_odd} (among those near any face)")
print(f"\n{'face d %':>8s} {'pdb':6s} {'cell (a b c alpha beta gamma)':45s} {'class':>5s} {'|H|':>4s} {'LePage':>6s}")
for d, pdb, cell, ncl, h, lp in kept[:60]:
    print(f"{100 * d:8.3f} {pdb:6s} {str(cell):45s} {ncl:5d} {h:4d} {lp:6d}")

import csv
with open(here / "c2_blind_face_search.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pdb_id", "a", "b", "c", "alpha", "beta", "gamma", "blind_face_distance_pct", "class_size", "lattice_order", "lepage_order_3deg"])
    for d, pdb, cell, ncl, h, lp in kept:
        w.writerow([pdb, *cell, f"{100 * d:.4f}", ncl, h, lp])
