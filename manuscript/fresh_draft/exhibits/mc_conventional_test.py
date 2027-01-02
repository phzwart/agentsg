"""Which mC blind faces survive in the International Tables C 1 2 1 cell?

For each mC blind face of the edge examples (delone_edge_examples.py: frames A and B on
either side of the face, both with exact mC symmetry, as metrics in one common labelled
basis), the conventional cell is built on each side by the International Tables rule for
C 1 2 1 (cell choice 1): b along the twofold, a and c in the net perpendicular to b, the
cell C-centred, so that (a + b)/2 is a lattice vector, a and c the shortest such choice,
beta >= 90 deg, right-handed. The rule reads the twofold from agentsg's lattice symmetry.

Because A and B are written in one common basis, the change of conventional cell across
the face is T = V_A^-1 V_B. A face is a gauge face when T lies in 2/m (the conventional
cell does not change), and survives otherwise. Ties in the rule (two shortest choices
of equal length) are reported, since they mark the rule's own boundaries.
"""
import contextlib
import io
import itertools
import pathlib
import sys
import numpy as np

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here.parents[2] / "agentsg" / "src"))
from agentsg.lattice_symmetry import lattice_symmetry

_g = {"__file__": str(here / "delone_edge_examples.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_edge_examples.py").read_text(), "edges", "exec"), _g)
cases = _g["cases"]

BOX = np.array([v for v in itertools.product(range(-4, 5), repeat=3) if any(v)], float)
TWO_M = [np.eye(3), -np.eye(3), np.diag([-1.0, 1.0, -1.0]), np.diag([1.0, -1.0, 1.0])]
MC_SORTS = {"S16", "S17", "S18", "S19", "S21"}


def params(G):
    a, b, c = np.sqrt(np.diag(G))
    return (a, b, c, *np.degrees(np.arccos([G[1, 2] / (b * c), G[0, 2] / (a * c), G[0, 1] / (a * b)])))


def conventional_c2(G, rtol=1e-6):
    ls = lattice_symmetry(tuple(params(G)), 1.0, 1.0)
    rots = [np.array([[float(x) for x in r] for r in op.W.rows]) for op in ls.operations]
    two = [M for M in rots if abs(np.linalg.det(M) - 1) < 1e-9 and not np.allclose(M, np.eye(3))]
    if len(two) != 1:
        return None, f"lattice symmetry order {ls.order}"
    M = two[0]
    col = next(c for c in (M + np.eye(3)).T if np.any(np.abs(c) > 1e-9))
    b = col / np.gcd.reduce(np.rint(np.abs(col[np.abs(col) > 0.5])).astype(int))
    plane = BOX[np.all(np.abs(BOX @ (M + np.eye(3)).T) < 1e-9, axis=1)]
    plane = plane[np.argsort(np.einsum("ni,ij,nj->n", plane, G, plane))]
    w1 = plane[0]
    areas = np.linalg.norm(np.cross(w1, plane), axis=1)
    amin = areas[areas > 1e-9].min()
    w2 = plane[np.nonzero(np.abs(areas - amin) < 1e-9)[0][0]]
    S = np.column_stack([b, w1, w2])
    if round(abs(np.linalg.det(S))) != 2:
        return None, "not C-centred"
    for e in np.eye(3):
        coef = np.linalg.solve(S, 2 * e)
        if round(coef[0]) % 2 == 1:
            cls = tuple(np.rint(coef[1:]).astype(int) % 2)
            break
    net = [(s, t) for s in range(-6, 7) for t in range(-6, 7) if (s, t) != (0, 0)]
    q = lambda v: float(v @ G @ v)
    a_c = sorted(((q(s * w1 + t * w2), s, t) for s, t in net if (s % 2, t % 2) == cls))
    ties = []
    # +-a is one choice; a tie is a different vector of the same length
    if len(a_c) > 2 and abs(a_c[2][0] - a_c[0][0]) <= rtol * a_c[0][0]:
        ties.append("a")
    a = a_c[0][1] * w1 + a_c[0][2] * w2
    sa, ta = a_c[0][1], a_c[0][2]
    c_c = sorted((q(s * w1 + t * w2), s, t) for s, t in net if abs(sa * t - ta * s) == 1)
    if len(c_c) > 2 and abs(c_c[2][0] - c_c[0][0]) <= rtol * c_c[0][0]:
        ties.append("c")
    c = c_c[0][1] * w1 + c_c[0][2] * w2
    if a @ G @ c > 0:
        c = -c
    V = np.column_stack([a, b, c])
    if np.linalg.det(V) < 0:
        V[:, 1] = -V[:, 1]
    return V, ",".join(ties) or "none"


print(f"{'face':12s} {'T = V_A^-1 V_B':38s} {'kind':9s} ties A / B   cell A (C2) -> cell B (C2)")
for label, kind, GA, GB in cases:
    src, tgt = label.split("->")
    if kind != "blind" or src not in MC_SORTS:
        continue
    VA, tA = conventional_c2(GA)
    VB, tB = conventional_c2(GB)
    if VA is None or VB is None:
        print(f"{label:12s} no C2 cell: {tA} / {tB}")
        continue
    T = np.linalg.solve(VA, VB)
    gauge = any(np.allclose(T, W, atol=1e-6) for W in TWO_M)
    ca = tuple(round(x, 2) for x in params(VA.T @ GA @ VA))
    cb = tuple(round(x, 2) for x in params(VB.T @ GB @ VB))
    print(f"{label:12s} {str(np.round(T, 3).tolist()):38s} {'gauge' if gauge else 'SURVIVES':9s} {tA} / {tB}   {ca} -> {cb}")


# ---------------------------------------------------------------- many points per face
# The worked example is one point on each face. Sample the face: random values for the
# sort's other classes, the face class pushed to +eps and -eps of the typical value.
dg = _g  # delone_edge_examples ran delone_graph; its names are in _g
sorts, edges, names, metric_from_conorms = dg["sorts"], dg["edges"], dg["names"], dg["metric_from_conorms"]
rng = np.random.default_rng(31)
N = 300
print(f"\nSampling {N} points on each mC blind face (eps = 2% of the typical value)")
print(f"{'face':12s} {'class':>5s} {'gauge':>6s} {'survives':>8s} {'ties':>5s} {'skipped':>7s}")
for key, tgt, ncl, kind, cl in edges:
    if kind != "blind" or names[key] not in MC_SORTS:
        continue
    d = sorts[key]
    g_, s_, t_, k_ = 0, 0, 0, 0
    for _ in range(N):
        vals = np.zeros(6)
        for c in d["classes"]:
            v = rng.uniform(1.0, 3.0)
            for m in c:
                vals[m] = v
        qa, qb = vals.copy(), vals.copy()
        qa[list(cl)] = 0.04; qb[list(cl)] = -0.04
        GA, GB = metric_from_conorms(qa), metric_from_conorms(qb)
        if min(np.linalg.eigvalsh(GA).min(), np.linalg.eigvalsh(GB).min()) <= 0:
            k_ += 1; continue
        VA, tA = conventional_c2(GA)
        VB, tB = conventional_c2(GB)
        if VA is None or VB is None:
            k_ += 1; continue
        if tA != "none" or tB != "none":
            t_ += 1
        T = np.linalg.solve(VA, VB)
        if any(np.allclose(T, W, atol=1e-6) for W in TWO_M):
            g_ += 1
        else:
            s_ += 1
    print(f"{names[key] + '->' + names.get(tgt, '?'):12s} {ncl:5d} {g_:6d} {s_:8d} {t_:5d} {k_:7d}")
