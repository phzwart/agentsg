"""Exploratory sweep for C4: how long is the list at Le Page's 3 degrees?

Not the formal test of C4 (that needs real crystals the sandbox has not used).

For each ideal lattice (one per Bravais type, primitive reduced cell):
  - two frames A and B: independent perturbations of the ideal metric, each at an
    exact affine-invariant distance p from it (random traceless strain);
  - bands: Le Page's 3 degrees (14.8%) and 1 degree (4.9%), through the twofold price (A9);
  - truth: every unimodular R (entries -1..1) with d(R^T G_A R, G_B) <= delta;
  - procedure (C3): loops of A priced within delta + p0, times one operator P0,
    filtered at delta; checked against the truth;
  - indexings for a crystal with only inversion symmetry: operators / 2
    (an upper bound; a crystal with point group of order g has about operators / g).
Distances are relative (log-eigenvalue), so needles and plates are priced like
equant cells.
"""
import itertools
import numpy as np

BANDS = {deg: 2 * np.sqrt(2) * np.arctanh(np.sin(np.radians(deg))) for deg in (3.0, 1.0)}  # A9 twofold conversion
MAGS = [0.0, 0.005, 0.01, 0.02, 0.04, 0.08]
SEEDS = 5
rng = np.random.default_rng(20270101)

# ---------------------------------------------------------------- tools
def cart(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    cx = np.cos(be)
    cy = (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    return np.array([[a, 0, 0], [b * np.cos(ga), b * np.sin(ga), 0],
                     [c * cx, c * cy, c * np.sqrt(1 - cx * cx - cy * cy)]]).T  # columns


def selling_reduce(B, eps=1e-9):
    S = np.column_stack([B, -B.sum(axis=1)])
    for _ in range(1000):
        D = S.T @ S
        bad = [(i, j) for i in range(4) for j in range(i + 1, 4) if D[i, j] > eps * D.trace()]
        if not bad:
            return S[:, :3]
        i, j = bad[0]
        vi = S[:, i].copy()
        for k in range(4):
            if k not in (i, j):
                S[:, k] = S[:, k] + vi
        S[:, i] = -vi
    raise RuntimeError("no convergence")


def sqrtm_spd(G):
    w, V = np.linalg.eigh(G)
    return V @ np.diag(np.sqrt(w)) @ V.T


def perturb(G, p):
    if p == 0:
        return G.copy()
    X = rng.normal(size=(3, 3))
    X = (X + X.T) / 2
    X -= np.trace(X) / 3 * np.eye(3)
    X *= p / np.linalg.norm(X)
    w, V = np.linalg.eigh(X)
    E = V @ np.diag(np.exp(w)) @ V.T
    R = sqrtm_spd(G)
    return R @ E @ R


def prices(Rs, GA, GB):
    """d(R^T GA R, GB) for a stack of R."""
    W = np.linalg.inv(sqrtm_spd(GB))
    M = W @ np.einsum("nji,jk,nkl->nil", Rs, GA, Rs) @ W
    lw = np.log(np.linalg.eigvalsh((M + np.transpose(M, (0, 2, 1))) / 2))
    return np.sqrt(((lw - lw.mean(axis=1, keepdims=True)) ** 2).sum(axis=1))


R1 = np.array([np.array(e).reshape(3, 3) for e in itertools.product((-1, 0, 1), repeat=9)])
R1 = R1[np.abs(np.rint(np.linalg.det(R1))) == 1].astype(int)

# ---------------------------------------------------------------- lattices
def centred(conv, centres):
    """Primitive reduced basis of a centred lattice, from conventional columns."""
    vecs = [conv[:, i] for i in range(3)] + [conv @ np.array(t) for t in centres]
    best = None
    for trip in itertools.combinations(vecs + [-v for v in vecs], 3):
        B = np.column_stack(trip)
        v = abs(np.linalg.det(B))
        if v > 1e-6 and (best is None or v < best[0] - 1e-6):
            best = (v, B)
    return selling_reduce(best[1])


lattices = {
    "cP 50": cart(50, 50, 50, 90, 90, 90),
    "cI 50": centred(cart(50, 50, 50, 90, 90, 90), [(0.5, 0.5, 0.5)]),
    "cF 50": centred(cart(50, 50, 50, 90, 90, 90), [(0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]),
    "tP 50 80": cart(50, 50, 80, 90, 90, 90),
    "tI 50 80": centred(cart(50, 50, 80, 90, 90, 90), [(0.5, 0.5, 0.5)]),
    "hP 60 100": cart(60, 60, 100, 90, 90, 120),
    "hR 50 100deg": cart(50, 50, 50, 100, 100, 100),
    "oP 40 55 80": cart(40, 55, 80, 90, 90, 90),
    "oC 40 55 80": centred(cart(40, 55, 80, 90, 90, 90), [(0.5, 0.5, 0)]),
    "mP 40 55 80 b100": cart(40, 55, 80, 90, 100, 90),
    "mP 120.7 189.1 129.4 b91.2 (PSII)": cart(120.7, 189.1, 129.4, 90, 91.2, 90),
    "needle oP 20 25 300": cart(20, 25, 300, 90, 90, 90),
    "plate oP 150 160 20": cart(150, 160, 20, 90, 90, 90),
    "aP 40 55 80 95 100 105": cart(40, 55, 80, 95, 100, 105),
}

for DEG, DELTA in BANDS.items():
    print(f"\n================ Le Page {DEG:.0f} deg")
    # ---------------------------------------------------------------- sweep
    rows = []
    for name, B0 in lattices.items():
        B0 = selling_reduce(B0.copy())
        G0 = B0.T @ B0
        for p in MAGS:
            for s in range(SEEDS if p > 0 else 1):
                GA, GB = perturb(G0, p), perturb(G0, p)
                d = prices(R1, GA, GB)
                truth = set(map(bytes, R1[d <= DELTA].astype(np.int8)))
                n_ops = len(truth)
                ok = None
                if n_ops:
                    i0 = int(np.argmin(d))
                    p0, P0 = d[i0], R1[i0]
                    loops = R1[prices(R1, GA, GA) <= DELTA + p0]
                    cand = np.einsum("nij,jk->nik", loops, P0)
                    cand = cand[prices(cand, GA, GB) <= DELTA]
                    ok = set(map(bytes, cand.astype(np.int8))) == truth
                rows.append((name, p, s, n_ops, ok))

    print(f"Band {100 * DELTA:.1f}% ({DEG:.0f} deg); frames A and B each at distance p from the ideal; {SEEDS} seeds per p\n")
    print(f"{'lattice':36s} " + " ".join(f"p={100 * p:4.1f}%" for p in MAGS))
    for name in lattices:
        cells = []
        for p in MAGS:
            ns = [r[3] for r in rows if r[0] == name and r[1] == p]
            cells.append(f"{min(ns):3d}-{max(ns):<3d}" if min(ns) != max(ns) else f"{ns[0]:7d}")
        print(f"{name:36s} " + " ".join(f"{c:>7s}" for c in cells))
    checked = [r for r in rows if r[4] is not None]
    print(f"\nOperators from A to B within the band (indexings for an inversion-only crystal: half of these).")
    print(f"Procedure (loops within delta + p0, times P0, filtered) equals brute force in {sum(r[4] for r in checked)} of {len(checked)} cases.")
    print(f"Cases with an empty list (A and B further apart than the band): {sum(r[3] == 0 for r in rows)}")
