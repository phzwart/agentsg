"""For the C2 entries where Le Page and cosym both miss: is the other-side cell deposited?

For each entry A in figure1_candidates.csv, look for other C2 entries N of the same
crystal form (same lattice within 3%: the cheapest operator between the reduced cells,
by exact enumeration, costs at most 3%). Sort each N by side of A's blind face:
  - same side: the cheapest operator from A's reduced cell to N's is a symmetry of A's
    reduced cell (N reduces to the same labelled cell);
  - other side: the cheapest operator is not (N reduces to the other cell across the
    face, so A and N are indexed differently by any single-cell method).
Only space group 5 is searched; a form deposited in P1 or another group is not seen.
"""
import contextlib
import csv
import io
import pathlib
import numpy as np
import duckdb

here = pathlib.Path(__file__).parent
_g = {"__file__": str(here / "delone_graph.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
globals().update({k: v for k, v in _g.items() if not k.startswith("__")})

SAME_FORM = 0.03

con = duckdb.connect(str(here.parents[2] / "data" / "pdb_cells.duckdb"), read_only=True)
rows = con.execute("select pdb_id, a, b, c, alpha, beta, gamma, r0, r1, r2, r3, r4, r5 "
                   "from cells where sg_number = 5").fetchall()
ids = [r[0] for r in rows]
cellmap = {r[0]: r[1:7] for r in rows}
roots = np.array([r[7:13] for r in rows], float)
vol = []
for r in rows:
    try:
        B = centred(cart(*r[1:7]), [(0.5, 0.5, 0.0)])
        vol.append(abs(np.linalg.det(B)))
    except Exception:
        vol.append(np.nan)
vol = np.array(vol)

red_cache = {}


def red(pdb):
    if pdb not in red_cache:
        B = selling_reduce(centred(cart(*cellmap[pdb]), [(0.5, 0.5, 0.0)]).copy())
        red_cache[pdb] = B.T @ B
    return red_cache[pdb]


targets = [r["pdb_id"] for r in csv.DictReader(open(here / "figure1_candidates.csv"))]
index = {p: i for i, p in enumerate(ids)}
out = []
for pdb in targets:
    i = index[pdb]
    rn = np.linalg.norm(roots[i])
    cand = np.nonzero((np.abs(vol / vol[i] - 1) < 0.06) &
                      (np.linalg.norm(roots - roots[i], axis=1) < 0.06 * rn))[0]
    NA = red(pdb)
    H = within(NA, NA, 1e-6)
    Hs = {h.astype(int).tobytes() for h in H}
    same, other = [], []
    for j in cand:
        if j == i or not np.isfinite(vol[j]):
            continue
        try:
            NN = red(ids[j])
        except Exception:
            continue
        ops = within(NA, NN, SAME_FORM)
        if len(ops) == 0:
            continue
        R = ops[np.argmin(prices(ops, NA, NN))]
        (same if R.astype(int).tobytes() in Hs else other).append(ids[j])
    out.append((pdb, len(same), len(other), " ".join(other[:10])))

with open(here / "c2_other_side_deposits.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pdb_id", "same_form_same_side", "same_form_other_side", "other_side_examples"])
    w.writerows(out)
n = len(out)
with_nb = sum(1 for r in out if r[1] + r[2] > 0)
with_other = sum(1 for r in out if r[2] > 0)
print(f"entries checked: {n}; with another deposit of the same form (within {100 * SAME_FORM:.0f}%): {with_nb}")
print(f"with at least one same-form deposit on the other side of the blind face: {with_other}")
print(f"pairs across the face, counted from each entry: {sum(r[2] for r in out)}")
