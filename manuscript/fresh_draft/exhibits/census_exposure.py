"""C8: exposure of every deposited crystal form to a reduction boundary that keeps the lattice symmetry.

Source: the agentsg PDB cell snapshot (Zenodo 10.5281/zenodo.22986222), all entries.

Per entry:
  1. primitive cell from the conventional cell and the centring letter of the space-group
     symbol (H = hexagonal setting of R), Selling-reduced;
  2. Selling parameters split into zeros and classes of equal value (equal up to the
     rounding of the deposited cell);
  3. for each class, the cell with that class set to zero. Whether that boundary keeps or
     raises the lattice symmetry is read from the pattern (zeros, classes, class zeroed),
     classified once per pattern on an ideal cell with the Delone-graph machinery;
  4. distance d = price(cell, boundary cell), an upper bound on the distance to the boundary.
Output per entry: the smallest d over symmetry-keeping boundaries and over raising ones.
A serial series of this form whose cells scatter by about d reaches across the boundary in P1.

Usage: python census_exposure.py [limit]
"""
import contextlib
import itertools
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


def primitive_reduced(cell, centres):
    conv = cart(*cell)
    B = centred(conv, centres) if centres else conv
    B = selling_reduce(B.copy())
    return B.T @ B





# Whether a boundary keeps or raises the symmetry depends only on the pattern of zero and
# equal Selling parameters of the cell and on which class is set to zero. Each pattern is
# classified once, on an ideal cell realized from it (delone_graph's realize, holohedry,
# sort_of), and cached: the deposited metrics never enter a symmetry enumeration.
_KIND = {}


def boundary_kinds(zeros, classes):
    key = (zeros, classes)
    if key not in _KIND:
        h = len(holohedry(realize(zeros, classes)))
        out = {}
        for cl in classes:
            z2 = zeros | cl
            nonzero = set(range(6)) - z2
            rest = frozenset(c for c in classes if c != cl)
            if len(nonzero) < 3 or not connected(nonzero) or np.linalg.eigvalsh(realize(z2, rest)).min() <= 1e-9:
                continue
            out[cl] = "keep" if sort_of(z2, rest)[1] == h else "raise"
        _KIND[key] = (h, out)
    return _KIND[key]

CENTRES = {
    "P": [], "C": [(0.5, 0.5, 0.0)], "A": [(0.0, 0.5, 0.5)], "B": [(0.5, 0.0, 0.5)],
    "I": [(0.5, 0.5, 0.5)], "F": [(0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)],
    "H": [(2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)],
}


def system(n):
    for top, name in ((2, "triclinic"), (15, "monoclinic"), (74, "orthorhombic"), (142, "tetragonal"),
                      (167, "trigonal"), (194, "hexagonal"), (230, "cubic")):
        if n <= top:
            return name


def exposure(cell, letter):
    G = primitive_reduced(cell, CENTRES[letter])
    if not np.all(np.isfinite(G)) or np.linalg.eigvalsh(G).min() <= 0:
        return None
    p = conorms_of(G)
    zeros = frozenset(k for k in range(6) if p[k] <= 1e-6 * p.max())
    classes = frozenset(frozenset(c) for c in classes_of(p) if c[0] not in zeros)
    h, kinds = boundary_kinds(zeros, classes)
    dk = dr = np.inf
    for cl, kind in kinds.items():
        q = p.copy(); q[list(cl)] = 0
        Gf = metric_from_conorms(q)
        if np.linalg.eigvalsh(Gf).min() <= 0:
            continue
        try:
            d = price(G, Gf)
        except np.linalg.LinAlgError:
            continue
        if not np.isfinite(d):
            continue
        if kind == "keep":
            dk = min(dk, d)
        else:
            dr = min(dr, d)
    return h, dk, dr


if __name__ == "__main__":
    import csv, time
    con = duckdb.connect(str(DB), read_only=True)
    q = "select pdb_id, sg_number, sg_hm, a, b, c, alpha, beta, gamma from cells order by pdb_id"
    rows = con.execute(q + (" limit " + sys.argv[1] if len(sys.argv) > 1 else "")).fetchall()
    out = here / ("census_exposure.csv" if len(sys.argv) == 1 else "census_exposure_sample.csv")
    t0, bad = time.time(), 0
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pdb_id", "sg_number", "centring", "system", "lattice_order", "keep_boundary_pct", "raise_boundary_pct"])
        for i, (pdb, sg, hm, *cell) in enumerate(rows):
            letter = "H" if hm[0] in "HR" else hm[0]
            if hm[0] == "R":
                bad += 1; continue  # rhombohedral-axes cells: too few to matter here, skipped
            try:
                r = exposure(cell, letter)
            except Exception:
                r = None
            if r is None:
                bad += 1; continue
            h, dk, dr = r
            w.writerow([pdb, sg, letter, system(sg), h,
                        "" if not np.isfinite(dk) else f"{100 * dk:.4f}",
                        "" if not np.isfinite(dr) else f"{100 * dr:.4f}"])
    print(f"{len(rows)} entries, {bad} skipped, {time.time() - t0:.0f} s -> {out.name}")
