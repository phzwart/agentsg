"""Appendix: a worked example for every edge of the Delone-sort graph, and for every corner
where two faces meet.

For each edge (sort S, class c of Selling parameters set to zero):
  - face cell: generic values for S's other classes, class c at zero;
  - frames A and B: class c at +eps and -eps of the typical value, with small noise
    that keeps S's equalities (one factor per class); B lies beyond the face;
  - each frame Selling-reduced on its own;
  - truth: operators from A's reduced cell to B's within the band (3 deg, exact);
  - Le Page (re-implemented, Le Page 1982) on A's reduced cell at 3 deg: the order of
    the group its twofolds generate, against the order of S's symmetry. A larger group
    means Le Page sees a near-symmetry at this face. Candidates = that group applied
    to A's reduced cell; "missed" counts true operators outside it.
For each corner (two classes of S at zero together): frames in the four sign
quadrants, number of distinct reduced cells, and whether Le Page sees a near-symmetry.
"""
import itertools
import pathlib
import numpy as np

here = pathlib.Path(__file__).parent
_g = {"__file__": str(here / "delone_graph.py")}
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
globals().update({k: v for k, v in _g.items() if not k.startswith("__")})
src3 = (here / "c5_triclinic_case.py").read_text()
exec(src3[src3.index("# ------------------------------------------------ Le Page twofold search"): src3.index("G_face = metric(")])

DELTA = BANDS[3.0]
EPS = 0.02
rng2 = np.random.default_rng(45)


def conorm_vals(classes, zero_cls=(), signs=()):
    vals = np.zeros(6)
    for cl in classes:
        v = rng2.uniform(1.0, 3.0)
        for k in cl:
            vals[k] = v
    return vals


def frame_metric(vals, classes, pushes):
    """pushes: list of (class, value) set after noise; noise one factor per class."""
    v = vals.copy()
    for cl in classes:
        f = np.exp(rng2.normal(scale=0.002))
        for k in cl:
            v[k] *= f
    for cl, val in pushes:
        for k in cl:
            v[k] = val
    return metric_from_conorms(v)


def reduced(G):
    B = np.linalg.cholesky(G).T
    Bred = selling_reduce(B.copy())
    M = np.rint(np.linalg.solve(B, Bred)).astype(int)
    return M.T @ G @ M, M


def analyse(GA, GB, order_S):
    NA, MA = reduced(GA)
    NB, MB = reduced(GB)
    truth = within(NA, NB, DELTA)
    K = lepage_group(NA, 3.0)
    T = {R.tobytes() for R in truth}
    L = {k.tobytes() for k in K if price(k.T @ NA @ k, NB) <= DELTA}
    p0 = prices(truth, NA, NB).min() if len(truth) else float("nan")
    flipped = not np.array_equal(MA, MB)
    return dict(truth=len(T), lp_order=len(K), sees=len(K) > order_S, missed=len(T - L), p0=p0, flipped=flipped)


def price(G1, G2):
    return float(prices(np.eye(3, dtype=int)[None], G1, G2)[0])


rows = []
cases = []  # (edge label, kind, GA, GB) for re-use by other scripts
for key, d in sorted(sorts.items(), key=lambda kv: names[kv[0]]):
    typical = 2.0
    for e in [e for e in edges if e[0] == key]:
        _, tgt, _, kind, cl = e
        order_T = next((dd["order"] for kk, dd in sorts.items() if kk == tgt), None)
        # redraw until the face cell has no accidental near-symmetry: Le Page at 3 deg
        # on the face finds exactly the target sort's symmetry, and on frame A exactly S's
        for _ in range(300):
            vals = conorm_vals(d["classes"])
            face = vals.copy(); face[list(cl)] = 0
            Gf = metric_from_conorms(face)
            GA = frame_metric(vals, d["classes"], [(cl, +EPS * typical)])
            GB = frame_metric(vals, d["classes"], [(cl, -EPS * typical)])
            if min(np.linalg.eigvalsh(GA).min(), np.linalg.eigvalsh(GB).min(), np.linalg.eigvalsh(Gf).min()) <= 0:
                continue
            Nf, _ = reduced(Gf)
            NA0, _ = reduced(GA)
            if len(lepage_group(Nf, 3.0)) == order_T and len(lepage_group(NA0, 3.0)) == (order_T if kind == "raising" else d["order"]):
                break
        else:
            print("no clean cell for", names[key], "->", names.get(tgt)); continue
        r = analyse(GA, GB, d["order"])
        cases.append((f"{names[key]}->{names.get(tgt, '?')}", kind, GA, GB))
        rows.append((names[key], names.get(tgt, "?"), kind, len(cl), d["order"], r))

print(f"Band {100 * DELTA:.1f}% (3 deg); frames at +/-{100 * EPS:.0f}% of a typical Selling parameter across the face.\n")
print(f"{'edge':10s} {'kind':8s} {'|cl|':>4s} {'|H_S|':>5s} {'flip':>5s} {'truth':>5s} {'cheapest':>9s} {'LePage |K|':>10s} {'sees':>5s} {'missed':>6s}")
for a, b, kind, ncl, order, r in rows:
    print(f"{a}->{b:5s} {kind:8s} {ncl:4d} {order:5d} {str(r['flipped']):>5s} {r['truth']:5d} {100 * r['p0']:8.2f}% {r['lp_order']:10d} {str(r['sees']):>5s} {r['missed']:6d}")

# ------------------------------------------------ corners: two classes at zero together
print("\nCorners where two faces of a sort meet (frames in the four sign quadrants):")
print(f"{'sort':5s} {'classes':8s} {'corner sort':11s} {'raises':>6s} {'distinct reduced cells':>22s} {'LePage sees':>11s}")
for key, d in sorted(sorts.items(), key=lambda kv: names[kv[0]]):
    for c1, c2 in itertools.combinations(sorted(d["classes"], key=sorted), 2):
        z2 = d["zeros"] | c1 | c2
        nonzero = set(range(6)) - z2
        if len(nonzero) < 3 or not connected(nonzero):
            continue
        rest = frozenset(c for c in d["classes"] if c not in (c1, c2))
        G0 = realize(z2, rest)
        if np.linalg.eigvalsh(G0).min() <= 1e-9:
            continue
        tgt, order2 = sort_of(z2, rest)
        for _ in range(300):
            vals = conorm_vals(d["classes"])
            face = vals.copy(); face[list(c1 | c2)] = 0
            Gf = metric_from_conorms(face)
            if np.linalg.eigvalsh(Gf).min() <= 0:
                continue
            if len(lepage_group(reduced(Gf)[0], 3.0)) == order2:
                break
        else:
            print("no clean corner for", names[key]); continue
        cells, sees = set(), False
        for s1, s2 in itertools.product((1, -1), repeat=2):
            G = frame_metric(vals, d["classes"], [(c1, s1 * EPS * 2), (c2, s2 * EPS * 2)])
            if np.linalg.eigvalsh(G).min() <= 0:
                continue
            N, M = reduced(G)
            cells.add(M.tobytes())
            sees = sees or len(lepage_group(N, 3.0)) > d["order"]
        expect = "yes" if order2 > d["order"] else "no"
        print(f"{names[key]:5s} {len(c1)},{len(c2):<6d} {names.get(tgt, '?'):11s} {str(order2 > d['order']):>6s} {len(cells):22d} {str(sees):>11s}")
