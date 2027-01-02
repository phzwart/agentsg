"""First synthetic problem case for the Le Page result (C5), by the face-offset procedure.

1. Sort and symmetry: monoclinic P, H = 2/m (unique axis b). Forced zeros: a.b, b.c.
2. Unforced face: the Selling parameter a.d = -(a.a + a.c) = 0, i.e. c cos(beta) = -a.
   Exact cell on it: a = 30, b = 40, c = 50 A, cos(beta) = -0.6 (beta = 126.87 deg).
3. Two frames pushed off the face in opposite directions, by the same price t, along
   the one free direction that moves a.c (the monoclinic angle); small noise in the
   free directions (a.a, b.b, c.c, a.c) that keep 2/m. Each frame is Selling-reduced
   on its own, as a processing program would.
4. For each t: truth (every operator from A's reduced cell to B's within the band,
   exact enumeration), Le Page (the group of A's twofolds within the band, applied to
   A's reduced cell), and C3 (loops of A within delta + p0, times one operator).
"""
import pathlib
import numpy as np

here = pathlib.Path(__file__).parent
src = (here / "c4_band_sweep.py").read_text()
exec(src[: src.index("lattices = {")])
src2 = (here / "fat_cells_sweep.py").read_text()
exec(src2[src2.index("def short_vectors"): src2.index("body = [(0.5, 0.5, 0.5)]")])

DELTA = BANDS[3.0]


def price(G1, G2):
    return float(prices(np.eye(3, dtype=int)[None], G1, G2)[0])


def generate(gens):
    grp = [np.eye(3, dtype=int), -np.eye(3, dtype=int)]
    seen = {g.tobytes() for g in grp}
    for g in grp:
        for s_ in gens:
            x = g @ s_
            if x.tobytes() not in seen:
                seen.add(x.tobytes())
                grp.append(x)
    return grp
rng = np.random.default_rng(7)


def mono_metric(a, b, c, cosb):
    return np.array([[a * a, 0, a * c * cosb], [0, b * b, 0], [a * c * cosb, 0, c * c]])


G_face = mono_metric(30.0, 40.0, 50.0, -0.6)


def frame(sign, t, noise=0.002):
    """Move a.c off the face so that the metric is at price t from G_face, then add noise."""
    # direction in metric space: change a.c only
    E = np.zeros((3, 3)); E[0, 2] = E[2, 0] = 1.0
    lo, hi = 0.0, 500.0  # keeps the metric positive definite
    for _ in range(80):  # bisection for the step that gives price t
        s = (lo + hi) / 2
        if price(G_face, G_face + sign * s * E) < t:
            lo = s
        else:
            hi = s
    G = G_face + sign * lo * E
    # noise that keeps 2/m: scale a.a, b.b, c.c, a.c independently
    D = np.diag(np.exp(rng.normal(scale=noise, size=3)))
    G = D @ G @ D
    G[0, 2] = G[2, 0] = G[0, 2] * np.exp(rng.normal(scale=noise))
    return G


def reduced(G):
    B = np.linalg.cholesky(G).T  # columns: a basis with metric G
    Bred = selling_reduce(B.copy())
    M = np.rint(np.linalg.solve(B, Bred)).astype(int)  # Bred = B M
    return M.T @ G @ M, M


def twofold_group(G, cut):
    Rs = within(G, G, cut)
    two = [R for R in Rs if round(np.linalg.det(R)) == 1 and np.array_equal(R @ R, np.eye(3, dtype=int))]
    return generate(two)


H = [np.diag(d) for d in [(1, 1, 1), (-1, -1, -1), (-1, 1, -1), (1, -1, 1)]]
assert all(np.allclose(h.T @ G_face @ h, G_face) for h in H)

print(f"Face cell: 30, 40, 50 A, beta {np.degrees(np.arccos(-0.6)):.2f} deg; band {100 * DELTA:.1f}% (3 deg)")
print(f"{'t':>6} {'A reduced to':>14} {'B reduced to':>14} {'truth':>6} {'Le Page':>8} {'missed':>7} {'C3':>5} {'cheapest true op':>18}")
for t in [0.0, 0.002, 0.005, 0.01, 0.02, 0.04, 0.06, 0.08]:
    GA, GB = frame(+1, t), frame(-1, t)
    GAr, MA = reduced(GA)
    GBr, MB = reduced(GB)
    truth = within(GAr, GBr, DELTA)
    T = {R.tobytes() for R in truth}
    K = twofold_group(GAr, DELTA)
    lepage = [k for k in K if price(k.T @ GAr @ k, GBr) <= DELTA]
    L = {k.astype(int).tobytes() for k in lepage}
    missed = len(T - L)
    if len(truth):
        d = prices(truth, GAr, GBr)
        P0, p0 = truth[np.argmin(d)], d.min()
        loops = within(GAr, GAr, DELTA + p0)
        cand = np.einsum("nij,jk->nik", loops, P0)
        cand = cand[prices(cand, GAr, GBr) <= DELTA]
        c3 = "ok" if {R.tobytes() for R in cand} == T else "DIFF"
        best = f"{100 * p0:.2f}% {'in K' if P0.tobytes() in {k.astype(int).tobytes() for k in K} else 'not in K'}"
    else:
        c3, best = "-", "-"
    tag = lambda M: "same" if np.array_equal(M, np.eye(3, dtype=int)) else "other"
    print(f"{100 * t:5.1f}% {tag(MA):>14} {tag(MB):>14} {len(T):6d} {len(L):8d} {missed:7d} {c3:>5} {best:>18}")
