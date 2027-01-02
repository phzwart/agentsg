"""The Delone-sort graph, built from scratch, and its blind faces.

A pattern on the six Selling parameters p_ij (edges of K4 on the superbase
v1..v4): a set of zeros, and a partition of the others into classes of equal
value. For generic class values the pattern gives a metric and its lattice
symmetry H (holohedry, by exact enumeration). A pattern is a Delone sort when
its equalities are exactly those H forces on the metrics H leaves unchanged.
Sorts are counted up to relabelling of the superbase (S4).

Edges: from a sort, set one class of Selling parameters to zero (that is, a face
reachable while keeping the sort's symmetry). The face is a new pattern; its
generic symmetry H' and forced equalities give the neighbouring sort.
  - raising edge: |H'| > |H|. Le Page's twofolds see the ambiguity.
  - blind edge:   |H'| = |H|. A reduction boundary that raises no symmetry.
    Cells near it reduce to different cells, and no near-twofold flags it.
Hubs: sorts where several blind faces meet.
"""
import itertools
import pathlib
from collections import defaultdict
import numpy as np

here = pathlib.Path(__file__).parent
src = (here / "c4_band_sweep.py").read_text()
exec(src[: src.index("lattices = {")])
src2 = (here / "fat_cells_sweep.py").read_text()
exec(src2[src2.index("def short_vectors"): src2.index("body = [(0.5, 0.5, 0.5)]")])

rng = np.random.default_rng(24)
EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
E_INDEX = {e: k for k, e in enumerate(EDGES)}
PERMS = list(itertools.permutations(range(4)))


def metric_from_conorms(p):
    """Basis v1, v2, v3 of the superbase with v_i.v_j = -p_ij."""
    S = np.zeros((4, 4))
    for (i, j), v in zip(EDGES, p):
        S[i, j] = S[j, i] = -v
    for i in range(4):
        S[i, i] = -S[i].sum()
    return S[:3, :3]


def realize(zeros, classes):
    vals = np.zeros(6)
    for cl in classes:
        v = rng.uniform(1.0, 3.0)
        for k in cl:
            vals[k] = v
    return metric_from_conorms(vals)


def holohedry(G):
    return within(G, G, 1e-7)


def forced_partition(G, H, zeros):
    """Classes of Selling parameters forced equal by H on the metrics H leaves unchanged."""
    R = sum(np.kron(h.T, h.T) for h in H) / len(H)
    basis = []
    for i in range(3):
        for j in range(i, 3):
            X = np.zeros((3, 3)); X[i, j] = X[j, i] = 1
            basis.append(R @ X.reshape(-1))
    U, s, _ = np.linalg.svd(np.array(basis).T)
    V = [U[:, k].reshape(3, 3) for k in range(int((s > 1e-9).sum()))]
    B = np.vstack([np.eye(3), -np.ones((1, 3))])  # superbase in basis coordinates

    def conorms(M):
        S = B @ M @ B.T
        return np.array([-S[i, j] for i, j in EDGES])

    # impose the zeros, then take a random point near G in what remains
    C = np.array([conorms(M) for M in V]).T  # 6 x dim
    Z = sorted(zeros)
    if Z:
        _, s2, Vt = np.linalg.svd(C[Z])
        null = Vt[int((s2 > 1e-9).sum()):].T
    else:
        null = np.eye(len(V))
    coef = null @ rng.normal(size=null.shape[1])
    q = C @ coef
    nz = [k for k in range(6) if k not in zeros]
    classes, used = [], set()
    for k in nz:
        if k in used:
            continue
        cl = frozenset(m for m in nz if abs(q[m] - q[k]) < 1e-8)
        used |= cl
        classes.append(cl)
    return frozenset(classes)


def canon(zeros, classes):
    best = None
    for pm in PERMS:
        def mp(k):
            i, j = EDGES[k]
            a, b = sorted((pm[i], pm[j]))
            return E_INDEX[(a, b)]
        z = tuple(sorted(mp(k) for k in zeros))
        c = tuple(sorted(tuple(sorted(mp(k) for k in cl)) for cl in classes))
        key = (z, c)
        if best is None or key < best:
            best = key
    return best


def connected(nonzero):
    adj = defaultdict(set)
    for k in nonzero:
        i, j = EDGES[k]
        adj[i].add(j); adj[j].add(i)
    seen, stack = {0}, [0]
    while stack:
        x = stack.pop()
        for y in adj[x] - seen:
            seen.add(y); stack.append(y)
    return len(seen) == 4


def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for p in set_partitions(rest):
        for k in range(len(p)):
            yield p[:k] + [[first] + p[k]] + p[k + 1:]
        yield [[first]] + p


R1 = np.array([np.array(e).reshape(3, 3) for e in itertools.product((-1, 0, 1), repeat=9)])
R1 = R1[np.abs(np.rint(np.linalg.det(R1))) == 1].astype(int)
SB = np.vstack([np.eye(3), -np.ones((1, 3))])


def lattice_key(G):
    """Canonical key over every obtuse superbase of the lattice (one lattice, one key).

    A lattice with zero Selling parameters has several obtuse superbases, with
    different zero patterns; they all describe the same Delone sort.
    """
    best = None
    for M in R1:
        Gm = M.T @ G @ M
        S = SB @ Gm @ SB.T
        q = np.array([-S[i, j] for i, j in EDGES])
        if q.min() < -1e-9:
            continue
        zeros = frozenset(k for k in range(6) if abs(q[k]) < 1e-9)
        nz = [k for k in range(6) if k not in zeros]
        classes, used = [], set()
        for k in nz:
            if k in used:
                continue
            cl = frozenset(m for m in nz if abs(q[m] - q[k]) < 1e-9 * max(1, abs(q[k])))
            used |= cl
            classes.append(cl)
        key = canon(zeros, frozenset(classes))
        if best is None or key < best:
            best = key
    return best


# ------------------------------------------------ enumerate the sorts
sorts = {}
for nz_count in range(6, 2, -1):
    for nonzero in itertools.combinations(range(6), nz_count):
        if not connected(nonzero):
            continue
        zeros = frozenset(set(range(6)) - set(nonzero))
        for part in set_partitions(list(nonzero)):
            classes = frozenset(frozenset(c) for c in part)
            key = canon(zeros, classes)
            if key in sorts or key in getattr(canon, "rejected", set()):
                continue
            G = realize(zeros, classes)
            if np.linalg.eigvalsh(G).min() <= 1e-9:
                continue
            H = holohedry(G)
            if forced_partition(G, H, zeros) == classes:
                lk = lattice_key(G)
                if lk not in sorts:
                    sorts[lk] = dict(zeros=frozenset(lk[0]), classes=frozenset(frozenset(c) for c in lk[1]), order=len(H), G=G)
            else:
                canon.rejected = getattr(canon, "rejected", set()) | {key}

# ------------------------------------------------ edges
def sort_of(zeros, classes):
    G = realize(zeros, classes)
    H = holohedry(G)
    forced = forced_partition(G, H, zeros)
    G2 = realize(zeros, forced)
    return lattice_key(G2), len(H)


names = {}
for k, (key, d) in enumerate(sorted(sorts.items(), key=lambda kv: (-kv[1]["order"], len(kv[1]["zeros"]), kv[0]))):
    names[key] = f"S{k + 1:02d}"
edges = []
for key, d in sorts.items():
    for cl in d["classes"]:
        z2 = d["zeros"] | cl
        nonzero = set(range(6)) - z2
        if len(nonzero) < 3 or not connected(nonzero):
            continue
        rest = frozenset(c for c in d["classes"] if c != cl)
        G = realize(z2, rest)
        if np.linalg.eigvalsh(G).min() <= 1e-9:
            continue
        tgt, order2 = sort_of(z2, rest)
        kind = "blind" if order2 == d["order"] else "raising"
        edges.append((key, tgt, len(cl), kind, cl))

# ------------------------------------------------ report
voronoi = {6: "truncated octahedron", 5: "hexa-rhombic dodecahedron", 4: "4 nonzero", 3: "3 nonzero"}
print(f"Delone sorts found: {len(sorts)}\n")
print(f"{'sort':5s} {'|H|':>4s} {'zeros':>5s} {'classes':24s} {'faces':>5s} {'blind':>5s}  blind faces lead to")
for key, d in sorted(sorts.items(), key=lambda kv: names[kv[0]]):
    out = [e for e in edges if e[0] == key]
    blind = [e for e in out if e[3] == "blind"]
    cls = " ".join(str(len(c)) for c in sorted(d["classes"], key=len, reverse=True))
    print(f"{names[key]:5s} {d['order']:4d} {len(d['zeros']):5d} {cls:24s} {len(out):5d} {len(blind):5d}  "
          + ", ".join(sorted({names.get(e[1], '?') for e in blind})))
nb = sum(e[3] == "blind" for e in edges)
print(f"\nEdges: {len(edges)} ({nb} blind, {len(edges) - nb} raising)")
# blind chains: longest path of blind edges from each sort
adj = defaultdict(set)
for a, b, _, kind, *_ in edges:
    if kind == "blind" and b in sorts:
        adj[a].add(b)


def depth(k, seen=()):
    return 1 + max((depth(n, seen + (k,)) for n in adj[k] if n not in seen), default=0)


print("Longest chain of blind faces from each sort (number of sorts on it):")
print("  " + ", ".join(f"{names[k]}:{depth(k)}" for k in sorted(sorts, key=lambda k: names[k]) if adj[k]))

# ------------------------------------------------ data for the figure
import json
json.dump({
    "sorts": [{"name": names[k], "order": d["order"], "zeros": len(d["zeros"]),
               "classes": sorted((len(c) for c in d["classes"]), reverse=True)}
              for k, d in sorts.items()],
    "edges": [{"from": names[a], "to": names.get(b, "?"), "kind": kind} for a, b, _, kind, *_ in edges],
}, open(here / "delone_graph.json", "w"), indent=1)
