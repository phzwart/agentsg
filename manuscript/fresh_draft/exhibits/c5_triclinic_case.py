"""Triclinic accidental-zero case for the Le Page result (C5), with a fair baseline.

Face cell: aP, 40, 50, 60 A, alpha 100, beta 105, gamma 90 deg exactly. The zero
Selling parameter a.b is accidental: the lattice is triclinic (sort S23 on the graph),
and no twofold lies within 10 deg of alpha or beta.

Frames A and B are pushed off the face in opposite directions (gamma above and below
90 deg) by the same price t, with small generic noise. As a processing pipeline does,
each frame is Niggli-reduced on its own (Krivy & Gruber 1976, re-implemented here).

Baseline, re-implemented from the papers: Le Page's twofold search (Le Page 1982) on
A's Niggli cell at a given obliquity cutoff; its group K is the candidate list of
reindexing operators from A's Niggli cell to B's, kept where priced within the band.
Widening Le Page means raising the cutoff (3, 5 and 10 deg here).
Truth: every operator from A's Niggli cell to B's within the band (exact enumeration).
"""
import itertools
import pathlib
import numpy as np

here = pathlib.Path(__file__).parent
src = (here / "c4_band_sweep.py").read_text()
exec(src[: src.index("lattices = {")])
src2 = (here / "fat_cells_sweep.py").read_text()
exec(src2[src2.index("def short_vectors"): src2.index("body = [(0.5, 0.5, 0.5)]")])

DELTA = BANDS[3.0]
rng = np.random.default_rng(11)


def price(G1, G2):
    return float(prices(np.eye(3, dtype=int)[None], G1, G2)[0])


def metric(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    return np.array([[a * a, a * b * np.cos(ga), a * c * np.cos(be)],
                     [a * b * np.cos(ga), b * b, b * c * np.cos(al)],
                     [a * c * np.cos(be), b * c * np.cos(al), c * c]])


# ------------------------------------------------ Niggli reduction (Krivy & Gruber 1976)
def niggli(G, eps=1e-8):
    """Return (Niggli metric, integer M with G_niggli = M^T G M)."""
    M = np.eye(3, dtype=int)
    G = G.copy()

    def apply(T):
        nonlocal G, M
        G = T.T @ G @ T
        M = M @ T

    e = eps * np.trace(G)
    for _ in range(1000):
        A, B, C = G[0, 0], G[1, 1], G[2, 2]
        xi, eta, zeta = 2 * G[1, 2], 2 * G[0, 2], 2 * G[0, 1]
        if A > B + e or (abs(A - B) <= e and abs(xi) > abs(eta) + e):  # A1
            apply(np.array([[0, -1, 0], [-1, 0, 0], [0, 0, -1]])); continue
        if B > C + e or (abs(B - C) <= e and abs(eta) > abs(zeta) + e):  # A2
            apply(np.array([[-1, 0, 0], [0, 0, -1], [0, -1, 0]])); continue
        s = [0 if abs(x) <= e else (1 if x > 0 else -1) for x in (xi, eta, zeta)]
        if s[0] * s[1] * s[2] > 0:  # A3: make all positive
            apply(np.diag([-1 if s[0] < 0 else 1, -1 if s[1] < 0 else 1, -1 if s[2] < 0 else 1]))
        else:  # A4: make all non-positive
            f = [1, 1, 1]
            if s[0] > 0: f[0] = -1
            if s[1] > 0: f[1] = -1
            if s[2] > 0: f[2] = -1
            if np.prod(f) < 0:
                k = next((i for i in range(3) if s[i] == 0), None)
                if k is None:
                    k = 0  # fall back; product of signs already handled by A3 branch
                f[k] *= -1
            apply(np.diag(f))
        A, B, C = G[0, 0], G[1, 1], G[2, 2]
        xi, eta, zeta = 2 * G[1, 2], 2 * G[0, 2], 2 * G[0, 1]
        if abs(xi) > B + e or (abs(xi - B) <= e and 2 * eta < zeta - e) or (abs(xi + B) <= e and zeta < -e):  # A5
            apply(np.array([[1, 0, 0], [0, 1, -int(np.sign(xi))], [0, 0, 1]])); continue
        if abs(eta) > A + e or (abs(eta - A) <= e and 2 * xi < zeta - e) or (abs(eta + A) <= e and zeta < -e):  # A6
            apply(np.array([[1, 0, -int(np.sign(eta))], [0, 1, 0], [0, 0, 1]])); continue
        if abs(zeta) > A + e or (abs(zeta - A) <= e and 2 * xi < eta - e) or (abs(zeta + A) <= e and eta < -e):  # A7
            apply(np.array([[1, -int(np.sign(zeta)), 0], [0, 1, 0], [0, 0, 1]])); continue
        if xi + eta + zeta + A + B < -e or (abs(xi + eta + zeta + A + B) <= e and 2 * (A + eta) + zeta > e):  # A8
            apply(np.array([[1, 0, 1], [0, 1, 1], [0, 0, 1]])); continue
        return G, M
    raise RuntimeError("Niggli reduction did not converge")


# ------------------------------------------------ Le Page twofold search (Le Page 1982)
def lepage_group(G, cutoff_deg, r=2):
    Gi = np.linalg.inv(G)
    us = [np.array(u) for u in itertools.product(range(-r, r + 1), repeat=3) if any(u)]
    found = []
    for u in us:
        for h in us:
            uh = int(u @ h)
            if uh not in (1, 2):
                continue
            # obliquity: angle between direct vector u and reciprocal vector h (Cartesian)
            cosd = uh / np.sqrt((u @ G @ u) * (h @ Gi @ h))
            d = np.degrees(np.arccos(min(1.0, abs(cosd))))
            if d <= cutoff_deg:
                T = (2 * np.outer(u, h) / uh - np.eye(3))
                if np.allclose(T, np.rint(T)):
                    found.append(np.rint(T).astype(int))
    grp = [np.eye(3, dtype=int), -np.eye(3, dtype=int)]
    seen = {g.tobytes() for g in grp}
    for g in grp:
        for s in found:
            x = g @ s
            if x.tobytes() not in seen and np.abs(x).max() <= 4:
                seen.add(x.tobytes())
                grp.append(x)
    return grp


G_face = metric(40, 50, 60, 100, 105, 90)
S = np.vstack([np.eye(3), -np.ones((1, 3))]) @ G_face @ np.vstack([np.eye(3), -np.ones((1, 3))]).T
print("Face cell 40 50 60, 100 105 90; Selling parameters:",
      " ".join(f"{-S[i, j]:.0f}" for i, j in itertools.combinations(range(4), 2)))
print("Symmetry of the face lattice (operators):", len(within(G_face, G_face, 1e-7)))
for cut in (3, 5, 10):
    print(f"Le Page twofolds on the face cell within {cut} deg: group of order {len(lepage_group(G_face, cut))}")


def frame(sign, t, noise=0.001):
    E = np.zeros((3, 3)); E[0, 1] = E[1, 0] = 1.0
    lo, hi = 0.0, 1500.0
    for _ in range(80):
        s = (lo + hi) / 2
        if price(G_face, G_face + sign * s * E) < t:
            lo = s
        else:
            hi = s
    G = G_face + sign * lo * E
    X = rng.normal(scale=noise, size=(3, 3)); X = (X + X.T) / 2
    w, V = np.linalg.eigh(X)
    R = sqrtm_spd(G)
    return R @ (V @ np.diag(np.exp(w)) @ V.T) @ R


print(f"\nBand {100 * DELTA:.1f}% (3 deg). Frames A and B at price t on either side of the face; each Niggli-reduced.")
print(f"{'t':>6} {'gamma A':>8} {'gamma B':>8} {'truth':>6} {'cheapest':>9}   Le Page 3 / 5 / 10 deg: found (missed)")
for t in [0.002, 0.005, 0.01, 0.02, 0.04, 0.06]:
    GA, GB = frame(+1, t), frame(-1, t)
    NA, _ = niggli(GA)
    NB, _ = niggli(GB)
    truth = within(NA, NB, DELTA)
    T = {R.tobytes() for R in truth}
    p0 = prices(truth, NA, NB).min() if len(truth) else float("nan")
    cells = []
    for cut in (3, 5, 10):
        K = lepage_group(NA, cut)
        L = {k.tobytes() for k in K if price(k.T @ NA @ k, NB) <= DELTA}
        cells.append(f"{len(L)} ({len(T - L)})")
    ga = lambda G: np.degrees(np.arccos(G[0, 1] / np.sqrt(G[0, 0] * G[1, 1])))
    print(f"{100 * t:5.1f}% {params(NA)[5] if False else ga(GA):8.2f} {ga(GB):8.2f} {len(T):6d} {100 * p0:8.2f}%   " + " / ".join(cells))
print("\nNiggli cells of the two frames at t = 1%:")
GA, GB = frame(+1, 0.01), frame(-1, 0.01)
for nm, G in (("A", GA), ("B", GB)):
    N, M = niggli(G)
    a, b, c = np.sqrt(np.diag(N))
    al = np.degrees(np.arccos(N[1, 2] / (b * c))); be = np.degrees(np.arccos(N[0, 2] / (a * c))); ga = np.degrees(np.arccos(N[0, 1] / (a * b)))
    print(f"  {nm}: {a:.2f} {b:.2f} {c:.2f}  {al:.2f} {be:.2f} {ga:.2f}")
