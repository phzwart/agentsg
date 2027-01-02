"""Worked example of the symmetry-aware closure, the two groupoids and their cosets.

Cell: photosystem II, PDB 2WSC, P 1 21 1, 120.7 189.1 129.4 A, beta 91.2 deg.
Self-contained (numpy only), so it can be checked without the agentsg package.

Steps
1. Niggli cell N of the measured cell, and H: the monoclinic symmetry written in N.
2. Prices of every twofold of small index on N; choose the band; the twofolds
   priced within the band generate the snapped group K.
3. Snap: average the metric over K.
4. Closure: symmetry-aware Selling reduction on the snapped metric. A conorm is a
   tie only if it vanishes on every metric K leaves unchanged. Nodes are labelled
   bases, as integer matrices M with basis N M.
5. Full groupoid: every arrow M1^-1 M2 between nodes.
   Symmetry groupoid: same nodes, arrows with M2 M1^-1 in H (red).
6. Clusters under red arrows = cosets = distinct indexings; price each one on the
   measured metric; keep those within the band.
"""
import itertools
import numpy as np

EPS = 1e-9  # rounding guard only


def metric(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    return np.array([
        [a * a, a * b * np.cos(ga), a * c * np.cos(be)],
        [a * b * np.cos(ga), b * b, b * c * np.cos(al)],
        [a * c * np.cos(be), b * c * np.cos(al), c * c],
    ])


def params(G):
    a, b, c = np.sqrt(np.diag(G))
    al = np.degrees(np.arccos(G[1, 2] / (b * c)))
    be = np.degrees(np.arccos(G[0, 2] / (a * c)))
    ga = np.degrees(np.arccos(G[0, 1] / (a * b)))
    return a, b, c, al, be, ga


def price(G1, G2):
    """Affine-invariant distance after the best scale (twice the Hencky strain)."""
    w = np.linalg.eigvals(np.linalg.solve(G1, G2)).real
    lw = np.log(w)
    return float(np.sqrt(np.sum((lw - lw.mean()) ** 2)))


def superbase(M):
    return np.column_stack([M, -M.sum(axis=1)])  # four vectors, as columns in N's basis


def conorm_pairs():
    return [(i, j) for i in range(4) for j in range(i + 1, 4)]


# ---------------------------------------------------------------- 1. Niggli cell
G_meas = metric(120.7, 189.1, 129.4, 90.0, 91.2, 90.0)
# Niggli: sort lengths (120.7, 129.4, 189.1); old b becomes new c.
P_niggli = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]])  # columns: new a, b, c in old basis
if round(np.linalg.det(P_niggli)) < 0:
    P_niggli[:, 2] *= -1
G_N = P_niggli.T @ G_meas @ P_niggli
assert all(G_N[i, j] <= EPS for i, j in [(0, 1), (0, 2), (1, 2)]), "expected type 2"

# H: the monoclinic symmetry (2/m, with inversion), unique axis = new c.
H = [np.diag(d) for d in [(1, 1, 1), (-1, -1, -1), (-1, -1, 1), (1, 1, -1)]]
for h in H:
    assert np.allclose(h.T @ G_N @ h, G_N)


def in_group(X, grp):
    return any(np.array_equal(X, g) for g in grp)


# ------------------------------------------- 2. twofolds of small index, priced
def small_unimodular(r=1):
    for e in itertools.product(range(-r, r + 1), repeat=9):
        M = np.array(e).reshape(3, 3)
        if abs(round(np.linalg.det(M))) == 1:
            yield M


twofolds = []
for M in small_unimodular(1):
    if round(np.linalg.det(M)) == 1 and np.array_equal(M @ M, np.eye(3, dtype=int)) and not np.array_equal(M, np.eye(3, dtype=int)):
        twofolds.append((price(G_N, M.T @ G_N @ M), M))
twofolds.sort(key=lambda t: t[0])

BAND = 0.08  # 8%, the author's "maximal symmetry tolerable" (2027-01-01)
cheap = [M for p, M in twofolds if p <= BAND]


def generate(gens):
    grp = [np.eye(3, dtype=int), -np.eye(3, dtype=int)]
    changed = True
    while changed:
        changed = False
        for g in list(grp):
            for s in gens:
                x = g @ s
                if not in_group(x, grp):
                    grp.append(x)
                    changed = True
    return grp


K = generate(cheap)

# ------------------------------------------------------------------- 3. snap
G_snap = sum(k.T @ G_N @ k for k in K) / len(K)


# ------------------------------------------------------- 4. symmetry-aware closure
def invariant_basis(grp):
    """Basis of the symmetric 3x3 matrices left unchanged by every element of grp."""
    E = []
    for i in range(3):
        for j in range(i, 3):
            X = np.zeros((3, 3))
            X[i, j] = X[j, i] = 1
            E.append(X)
    R = sum(np.kron(g.T, g.T) for g in grp) / len(grp)  # Reynolds operator on vec(G)
    cols = [R @ X.reshape(-1) for X in E]
    U, s, _ = np.linalg.svd(np.array(cols).T)
    return [U[:, k].reshape(3, 3) for k in range(int((s > 1e-9).sum()))]


V_K = invariant_basis(K)


def forced_zero(u, v):
    """True when u.v vanishes for every metric K leaves unchanged."""
    return all(abs(u @ B @ v) < 1e-9 for B in V_K)


def obtuse(M, G):
    S = superbase(M)
    return all(S[:, i] @ G @ S[:, j] <= EPS for i, j in conorm_pairs())


def key(M):
    return tuple(M.reshape(-1))


start = np.eye(3, dtype=int)
assert obtuse(start, G_snap)
nodes = {key(start): start}
queue = [start]
while queue:
    M = queue.pop()
    S = superbase(M)
    nbrs = []
    for perm in itertools.permutations(range(4), 3):  # relabellings
        nbrs.append(S[:, perm])
    nbrs.append(-M)
    for i, j in conorm_pairs():  # Selling moves at forced zeros only
        if forced_zero(S[:, i], S[:, j]):
            T = S.copy()
            T[:, i] = -S[:, i]
            for k in range(4):
                if k not in (i, j):
                    T[:, k] = S[:, k] + S[:, i]
            for perm in itertools.permutations(range(4), 3):
                nbrs.append(T[:, perm])
    for X in nbrs:
        X = np.array(X, dtype=int)
        if abs(round(np.linalg.det(X))) == 1 and obtuse(X, G_snap) and key(X) not in nodes:
            nodes[key(X)] = X
            queue.append(X)
nodes = list(nodes.values())

# brute-force check: every labelled basis with entries in [-1, 1] obtuse on G_snap
brute = [M for M in small_unimodular(1) if obtuse(M, G_snap)]
assert {key(M) for M in brute} <= {key(M) for M in nodes}

# -------------------------------------------- 5. two groupoids, 6. cosets = clusters
n = len(nodes)
red = np.zeros((n, n), bool)
for a in range(n):
    Mi = np.linalg.inv(nodes[a])
    for b in range(n):
        X = np.rint(nodes[b] @ Mi).astype(int)  # arrow carried back to N's basis
        red[a, b] = in_group(X, H)

cluster = [-1] * n
cid = 0
for a in range(n):
    if cluster[a] < 0:
        for b in range(n):
            if red[a, b]:
                cluster[b] = cid
        cid += 1

ref = 0  # the identity node, the Niggli cell itself
rows = []
for c in range(cid):
    members = [b for b in range(n) if cluster[b] == c]
    R = np.rint(np.linalg.inv(nodes[ref]) @ nodes[members[0]]).astype(int)  # representative arrow
    p = price(G_N, R.T @ G_N @ R)  # price on the measured metric
    rows.append((p, c, len(members), R))
rows.sort(key=lambda t: t[0])


def fmt(M):
    return "[" + "; ".join(" ".join(f"{x:2d}" for x in r) for r in M) + "]"


if __name__ == "__main__" or True:
    print("Niggli cell:", " ".join(f"{x:.2f}" for x in params(G_N)))
    print("H (in Niggli basis): order", len(H))
    print("\nTwofolds (entries in -1..1) by price on the Niggli cell:")
    for p, M in twofolds[:8]:
        print(f"  {100 * p:6.2f}%  {fmt(M)}  {'in H' if in_group(M, H) else ''}")
    print(f"\nBand: {100 * BAND:.1f}%; twofolds within it: {len(cheap)}; snapped group K: order {len(K)}")
    print("Snapped cell:", " ".join(f"{x:.2f}" for x in params(G_snap)))
    print("Metrics left unchanged by K: dimension", len(V_K))
    print(f"\nClosure: {n} nodes (labelled bases); brute force within entries -1..1 found {len(brute)}, all in the closure")
    print(f"Red arrows (in H): {int(red.sum())} of {n * n}; clusters (cosets): {cid}, each of size {n // cid}")
    print(f"Expected count: nodes / |H| = {n}/{len(H)} = {n / len(H):.0f}")
    print("\nIndexings from the reference, priced on the measured cell:")
    for p, c, size, R in rows:
        if p > 2 * BAND:
            break
        mark = "within band" if p <= BAND else ""
        print(f"  {100 * p:7.2f}%  cluster {c:2d}  size {size}  rep {fmt(R)}  {mark}")
    print(f"  ... {sum(p > 2 * BAND for p, *_ in rows)} more clusters, all above twice the band")
    print("\nA9 check: twofold price 2*sqrt(2)*artanh(sin 1.2 deg) =",
          f"{100 * 2 * np.sqrt(2) * np.arctanh(np.sin(np.radians(1.2))):.2f}%")


# ------------------------------------------- 7. eliminate everything above the band
def node_price(M):
    return price(G_N, M.T @ G_N @ M)


kept = [M for M in nodes if node_price(M) <= BAND]
kept_keys = {key(M) for M in kept}
kept_clusters = sorted({cluster[b] for b in range(n) if key(nodes[b]) in kept_keys})

# the same walk, pruned: never step onto a node above the band
pr_nodes = {key(start): start}
queue = [start]
while queue:
    M = queue.pop()
    S = superbase(M)
    nbrs = [S[:, perm] for perm in itertools.permutations(range(4), 3)] + [-M]
    for i, j in conorm_pairs():
        if forced_zero(S[:, i], S[:, j]):
            T = S.copy()
            T[:, i] = -S[:, i]
            for k in range(4):
                if k not in (i, j):
                    T[:, k] = S[:, k] + S[:, i]
            nbrs += [T[:, perm] for perm in itertools.permutations(range(4), 3)]
    for X in nbrs:
        X = np.array(X, dtype=int)
        if abs(round(np.linalg.det(X))) == 1 and obtuse(X, G_snap) and key(X) not in pr_nodes and node_price(X) <= BAND:
            pr_nodes[key(X)] = X
            queue.append(X)

K_orbit = {key(np.rint(k).astype(int)) for k in K}  # nodes k, the snapped group applied to N

print(f"\nBand filter at {100 * BAND:.0f}%: {len(kept)} of {n} nodes kept, in {len(kept_clusters)} clusters of {len(kept) // max(1, len(kept_clusters))}")
print("Kept nodes are exactly the snapped group applied to N:", kept_keys == K_orbit)
print(f"Pruned walk (never leaving the band) reaches {len(pr_nodes)} nodes; same set as the filter: {set(pr_nodes) == kept_keys}")
for c in kept_clusters:
    members = [nodes[b] for b in range(n) if cluster[b] == c]
    print(f"  cluster {c}: price {100 * node_price(members[0]):.2f}%, nodes " + ", ".join(fmt(M) for M in members))
