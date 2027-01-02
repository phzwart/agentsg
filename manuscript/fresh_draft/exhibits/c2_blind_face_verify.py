"""Check the misses claimed for the real C2 candidates near a blind face.

For every entry in c2_blind_face_search.csv:
  - frame A: the deposited cell (primitive, Selling-reduced);
  - frame B: the same cell pushed across its nearest blind face, the face class of
    Selling parameters taken from +p to -p (B lies about 2d from A, inside the band);
  - truth: every operator from A's reduced cell to B's within the 3 deg band, by exact
    enumeration with no range limit (at least one must exist, or the case is dropped);
  - Le Page at 3 deg on A's reduced cell, its group applied to A: true operators found;
  - agentsg's cosym-style coset baseline for a P1 crystal (its most generous use) at
    2%, 2 deg and at 5%, 5 deg: true coset representatives found.
A claimed miss is confirmed when a method finds none of the true operators.
"""
import contextlib
import csv
import io
import pathlib
import sys
import numpy as np
import duckdb

here = pathlib.Path(__file__).parent
_b = {"__file__": str(here / "agentsg_baseline_edges.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "agentsg_baseline_edges.py").read_text(), "baseline", "exec"), _b)
run, G_ = _b["run"], _b["_g"]
within, DELTA, lepage_group, prices = G_["within"], G_["DELTA"], G_["lepage_group"], G_["prices"]
metric_from_conorms, SB, EDGES, connected, reduced = (G_[k] for k in ("metric_from_conorms", "SB", "EDGES", "connected", "reduced"))
cart, centred, selling_reduce = G_["cart"], G_["centred"], G_["selling_reduce"]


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
        cl = [m for m in range(6) if m not in used and abs(p[m] - p[k]) <= rtol * p.max()]
        used |= set(cl)
        out.append(cl)
    return out


def order(G):
    return len(within(G, G, 1e-6))


ids = [r["pdb_id"] for r in csv.DictReader(open(here / "c2_blind_face_search.csv"))]
if len(sys.argv) > 1:
    ids = ids[: int(sys.argv[1])]
con = duckdb.connect(str(here.parents[2] / "data" / "pdb_cells.duckdb"), read_only=True)
cells = {r[0]: r[1:] for r in con.execute(
    "select pdb_id, a, b, c, alpha, beta, gamma from cells where sg_number = 5").fetchall()}

tols = [(2.0, 2.0), (5.0, 5.0)]
out, skipped = [], 0
for pdb in ids:
    B0 = selling_reduce(centred(cart(*cells[pdb]), [(0.5, 0.5, 0.0)]).copy())
    GA = B0.T @ B0
    p = conorms_of(GA)
    h = order(GA)
    best = None
    for cl in classes_of(p):
        if p[cl[0]] <= 1e-6 * p.max():
            continue
        q = p.copy(); q[cl] = 0
        nz = [k for k in range(6) if q[k] > 0]
        if len(nz) < 3 or not connected(nz):
            continue
        Gf = metric_from_conorms(q)
        if np.linalg.eigvalsh(Gf).min() <= 0 or order(Gf) != h:
            continue
        d = price(GA, Gf)
        if best is None or d < best[0]:
            best = (d, cl)
    if best is None:
        skipped += 1
        continue
    q = p.copy(); q[best[1]] = -p[best[1]]
    GB = metric_from_conorms(q)
    if np.linalg.eigvalsh(GB).min() <= 0:
        skipped += 1
        continue
    NA, _ = reduced(GA)
    NB, _ = reduced(GB)
    truth = within(NA, NB, DELTA)
    if len(truth) == 0:
        skipped += 1
        continue
    T = {R.astype(int).tobytes() for R in truth}
    K = lepage_group(NA, 3.0)
    L = {k.astype(int).tobytes() for k in K}
    lp_found = len(T & L)
    r = []
    for t in tols:
        try:
            r.append(run(pdb, "blind", GA, GB, [t])[4])
        except RuntimeError:
            r.append("error")  # agentsg's tolerance group failed to close
    r = [None, None, None, None, r[0], None, r[1]]
    if len(out) % 100 == 0:
        print("progress", len(out), flush=True)
    out.append((pdb, 100 * best[0], 100 * float(prices(truth, NA, NB).min()), len(T), lp_found, r[4], r[6]))

with open(here / "c2_blind_face_verify.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pdb_id", "face_distance_pct", "cheapest_true_operator_pct", "true_operators",
                "lepage_3deg_found", "cosym_2pct_2deg_found_cosets", "cosym_5pct_5deg_found_cosets"])
    for row in out:
        w.writerow([row[0], f"{row[1]:.4f}", f"{row[2]:.4f}", *row[3:]])

n = len(out)
print(f"checked {n} candidates ({skipped} skipped: no blind face rebuilt, or no true operator)")
print(f"true operators exist (exact enumeration, no range limit): {n} of {n}")
for j, name in ((4, "Le Page 3 deg"), (5, "cosym 2%, 2 deg"), (6, "cosym 5%, 5 deg")):
    none = sum(r[j] == 0 for r in out)
    err = sum(r[j] == "error" for r in out)
    print(f"{name:18s}: finds none of the true operators in {none} of {n}; finds some in {n - none - err}; baseline error in {err}")
