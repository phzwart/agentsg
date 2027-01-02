"""Exact check of the tie sets of the International Tables C 1 2 1 rule (part A of the proof
in theory_mc_it_rule.md): the shortest vector of each centring class of a 2D net.

The net N perpendicular to b has a Gauss-reduced basis (u, v) with metric
[[p, r], [r, q]], scaled so that p = 1; the reduced domain is q >= 1, |r| <= 1/2.
A vector i u + j v has squared length f = i^2 + 2 i j r + j^2 q, linear in (q, r).
The three nonzero classes of N modulo 2N are (i, j) = (1, 0), (0, 1), (1, 1) mod 2.

Claims checked, with exact rational arithmetic, for every class vector in the box
|i|, |j| <= BOX (the analytic bound in the note covers the rest):
  (1, 0): +-u is strictly shortest on the whole domain;
  (0, 1): +-v is strictly shortest on the whole domain;
  (1, 1): the shortest are +-(u + v) or +-(u - v); every other class vector is strictly
          longer than both, so the only tie is |u + v| = |u - v|, that is r = 0.
A difference f_w - f_ref is linear in (q, r); it is positive on the domain if its
coefficient on q is >= 0 and it is positive at both vertices (q, r) = (1, +-1/2) and, where
the claim is split by the sign of r, at the vertex (1, 0) as well.
"""
from fractions import Fraction as F
import itertools

BOX = 9
VERTS = [(F(1), F(-1, 2)), (F(1), F(1, 2))]


def coef(i, j):
    """f = const + cq * q + cr * r for the vector i u + j v (p = 1)."""
    return F(i * i), F(j * j), F(2 * i * j)


def positive(diff, verts):
    c0, cq, cr = diff
    return cq >= 0 and all(c0 + cq * q + cr * r > 0 for q, r in verts)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


ok = True
# classes (1,0) and (0,1): one reference vector, whole domain
for cls, ref in (((1, 0), (1, 0)), ((0, 1), (0, 1))):
    fr = coef(*ref)
    for i, j in itertools.product(range(-BOX, BOX + 1), repeat=2):
        if (i % 2, j % 2) != cls or (i, j) in (ref, tuple(-x for x in ref)):
            continue
        if not positive(sub(coef(i, j), fr), VERTS):
            ok = False
            print("FAIL", cls, (i, j))
# class (1,1): longer than both u+v and u-v, split by the sign of r
upv, umv = coef(1, 1), coef(1, -1)
for i, j in itertools.product(range(-BOX, BOX + 1), repeat=2):
    if (i % 2, j % 2) != (1, 1) or (i, j) in ((1, 1), (-1, -1), (1, -1), (-1, 1)):
        continue
    w = coef(i, j)
    # r >= 0: max of the two is u+v; r <= 0: max is u-v
    if not (positive(sub(w, upv), [(F(1), F(0)), (F(1), F(1, 2))]) and
            positive(sub(w, umv), [(F(1), F(-1, 2)), (F(1), F(0))])):
        ok = False
        print("FAIL (1,1)", (i, j))
print(f"box |i|, |j| <= {BOX}: all claims hold" if ok else "a claim failed")
