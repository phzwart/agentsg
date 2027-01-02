"""Bravais type of each Delone sort, computed from its generic metric (not from memory).

Symmetry: holohedry by exact enumeration. Proper twofold rotations M (M^2 = I,
det M = 1) act on lattice coordinates; the axis is the shortest lattice vector
in ker(M - I).
  order 2: aP;  12: hR;  24: hP.
  order 4 (monoclinic): axis u and the two shortest independent lattice vectors
    in the plane perpendicular to u; cell volume over the primitive volume is
    1 for mP, 2 for mC.
  order 8, 16, 48: three mutually perpendicular twofold axes, shortest lattice
    vectors along them; volume ratio 1 = P, 2 = C or I (I when half their sum is a
    lattice vector), 4 = F.
"""
import itertools
import json
import pathlib
import contextlib, io
import numpy as np

here = pathlib.Path(__file__).parent
_g = {"__file__": str(here / "delone_graph.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
sorts, names, holohedry = _g["sorts"], _g["names"], _g["holohedry"]

vecs = np.array([v for v in itertools.product(range(-3, 4), repeat=3) if any(v)])


def is_lattice(x):
    return np.allclose(x, np.rint(x), atol=1e-8)


def bravais(G, H):
    order = len(H)
    if order == 2:
        return "aP"
    if order == 12:
        return "hR"
    if order == 24:
        return "hP"
    twofolds = [M for M in H if round(np.linalg.det(M)) == 1 and np.array_equal(M @ M, np.eye(3, dtype=int))
                and not np.array_equal(M, np.eye(3, dtype=int))]
    axes = []
    for M in twofolds:
        cand = [v for v in vecs if np.array_equal(M @ v, v)]
        axes.append(min(cand, key=lambda v: v @ G @ v))
    V0 = np.sqrt(np.linalg.det(G))
    if order == 4:
        u = axes[0]
        plane = sorted([v for v in vecs if abs(v @ G @ u) < 1e-9], key=lambda v: v @ G @ v)
        a = plane[0]
        c = next(v for v in plane if np.linalg.matrix_rank(np.array([a, v])) == 2)
        ratio = abs(np.linalg.det(np.array([a, u, c]).astype(float)))
        return "mP" if round(ratio) == 1 else "mC"
    system = {8: "o", 16: "t", 48: "c"}[order]
    fourfolds = [M for M in H if round(np.linalg.det(M)) == 1 and round(np.trace(M)) == 1]
    four_axes = []
    for M in fourfolds:
        cand = [v for v in vecs if np.array_equal(M @ v, v)]
        four_axes.append(min(cand, key=lambda v: v @ G @ v))
    best = None
    for u1, u2, u3 in itertools.combinations(axes, 3):
        if not (abs(u1 @ G @ u2) < 1e-9 and abs(u1 @ G @ u3) < 1e-9 and abs(u2 @ G @ u3) < 1e-9):
            continue
        if system == "c" and not all(any(np.array_equal(u, f) or np.array_equal(u, -f) for f in four_axes) for u in (u1, u2, u3)):
            continue
        if system == "t" and not any(np.array_equal(u, f) or np.array_equal(u, -f) for u in (u1, u2, u3) for f in four_axes):
            continue
        ratio = round(abs(np.linalg.det(np.array([u1, u2, u3]).astype(float))))
        if best is None or ratio < best[0]:
            best = (ratio, u1, u2, u3)
    if best is None:
        return "?"
    ratio, u1, u2, u3 = best
    if ratio == 1:
        return system + "P"
    if ratio == 4:
        return system + "F"
    if is_lattice((u1 + u2 + u3) / 2):
        return system + "I"
    if any(is_lattice((x + y) / 2) for x, y in ((u1, u2), (u1, u3), (u2, u3))):
        return system + "C"
    return "?"


labels = {}
for key, d in sorts.items():
    G = d["G"]
    labels[names[key]] = dict(bravais=bravais(G, holohedry(G)), zeros=len(d["zeros"]), order=d["order"])
for n in sorted(labels):
    print(n, labels[n])
json.dump(labels, open(here / "delone_bravais.json", "w"), indent=1)
counts = {}
for v in labels.values():
    counts[v["bravais"]] = counts.get(v["bravais"], 0) + 1
print("\nSorts per Bravais type:", dict(sorted(counts.items())))
