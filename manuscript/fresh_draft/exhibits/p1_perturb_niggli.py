"""Perturb the primitive cell of listed C2 crystals, Niggli-reduce, read off the P1 cell.

For a triclinic (P1) description the conventional cell is the Niggli-reduced cell.
Per crystal (2C90, 2IVU, 1GHX, all from figure1_candidates.csv):
  - primitive basis P of the deposited C-centred cell;
  - perturbed metric G' = P^T E P, E = expm(X), X random symmetric traceless with
    Frobenius norm p, so that the affine-invariant distance between G and G' is exactly p;
    p = 0.5%, 1% and 3%, 200 draws each, seeded;
  - Niggli reduction of G' (agentsg.cell.reduction.niggli_reduce, Grosse-Kunstleve,
    Sauter & Adams 2004): reduced cell and integer N with N^T G' N = G_red;
  - the P1 cell in terms of the deposited C2 axes: K = C N (columns = P1 basis vectors
    as rational combinations of a, b, c of the C2 cell);
  - side of the a = b face: sign of |a'| - |b'| of the perturbed C2 axes.
Reported: the distinct K, how often each occurs, on which side, with a sample P1 cell.
"""
import pathlib
import sys
from collections import Counter, defaultdict
from fractions import Fraction
import numpy as np
from scipy.linalg import expm

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here.parents[2] / "agentsg" / "src"))
from agentsg.cell.reduction import niggli_reduce

C = np.array([[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]])
CELLS = {"2C90": (70.299, 71.538, 72.354, 90.0, 100.41, 90.0),
         "2IVU": (71.409, 71.42, 78.834, 90.0, 101.23, 90.0),
         "1GHX": (72.3, 71.95, 72.96, 90.0, 101.54, 90.0)}
rng = np.random.default_rng(2027)


def cart(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    cx = np.cos(be); cy = (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    return np.array([[a, b * np.cos(ga), c * cx], [0, b * np.sin(ga), c * cy],
                     [0, 0, c * np.sqrt(1 - cx * cx - cy * cy)]])


def params(G):
    a, b, c = np.sqrt(np.diag(G))
    return (a, b, c, *np.degrees(np.arccos([G[1, 2] / (b * c), G[0, 2] / (a * c), G[0, 1] / (a * b)])))


def rat(K):
    return tuple(tuple(str(Fraction(float(x)).limit_denominator(4)) for x in row) for row in K)


rows = []
for name, cell in CELLS.items():
    conv = cart(*cell)
    P = conv @ C
    for p in (0.005, 0.01, 0.03):
        tally = Counter(); sample = {}; sides = defaultdict(Counter)
        for _ in range(200):
            X = rng.normal(size=(3, 3)); X = (X + X.T) / 2; X -= np.trace(X) / 3 * np.eye(3)
            X *= p / np.linalg.norm(X)
            Gp = P.T @ expm(X) @ P                      # metric of the perturbed lattice, primitive basis
            Gc = np.linalg.inv(C).T @ Gp @ np.linalg.inv(C)   # same lattice, C2 axes
            side = "a<b" if Gc[0, 0] < Gc[1, 1] else "a>b"
            red, N = niggli_reduce(*params(Gp))
            K = rat(C @ np.array(N, float))
            tally[K] += 1; sides[K][side] += 1
            sample.setdefault(K, red)
        for K, n in tally.most_common():
            rows.append((name, p, K, n, dict(sides[K]), sample[K]))

print("P1 (Niggli) cells after perturbing the primitive cell; K maps the C2 axes to the P1 axes")
cur = None
for name, p, K, n, side, red in rows:
    if (name, p) != cur:
        cur = (name, p)
        print(f"\n{name}  perturbation {100 * p:.1f}%  (deposited C2 cell {CELLS[name]})")
    print(f"  {n:3d}/200  sides {side}  K = {K}")
    print(f"           P1 cell {tuple(round(x, 2) for x in red)}")
