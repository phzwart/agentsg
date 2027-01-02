# C7: the fixed list of 6,096 matrices holds every reindexing operator

Theory note, 2027-01-01. A proof for small strain, a stated gap for finite strain, and numerical evidence. To be checked by the author.

## The set

U is the union, over the 38 zero patterns of Selling parameters, of the arrows between the reduced cells of a lattice with that pattern (groupoid.md, Section 6): 6,096 integer matrices of determinant ±1, entries up to 3 (agentsg, universal operators; checked in Lean). Which arrows a lattice has depends only on its zero pattern.

## Lemma (reduced bases near a lattice)

Let G0 be a metric. There is a neighbourhood V of G0 such that every reduced basis of every metric G in V is a reduced basis of G0.

Proof.

1. A superbase is obtuse for G when its six Selling parameters are nonnegative. Each parameter is linear in G, so the set of metrics for which a given superbase is obtuse is closed.
2. The superbases whose vectors are no longer than a fixed bound are finitely many, and the reduced bases of every G near G0 lie among them, because reduced vectors are shortest vectors and their lengths vary continuously with G.
3. For each of these finitely many superbases that is not obtuse for G0, some Selling parameter is negative at G0, hence negative on a neighbourhood of G0. Take V as the intersection of these neighbourhoods.
4. On V, a superbase obtuse for G is therefore obtuse for G0.

## Theorem (small strain)

Let A and B be metrics of one crystal, written in a common basis, both in the neighbourhood V of the true metric G0. Then every integer matrix between a reduced basis of A and a reduced basis of B lies in U.

Proof. By the lemma both reduced bases are reduced bases of G0. A matrix between two reduced bases of G0 is an arrow of the groupoid of G0, which lies in the arrow set of the zero pattern of G0, a subset of U.

## The gap (finite strain)

The size of V depends on G0: it is the distance from G0 to the nearest superbase that is obtuse nearby but not at G0. For measured cells farther apart than that, the path from A to B crosses boundaries of other lattices, and the operator is a product of arrows of several lattices. U is not known to be closed under such products. The claim that widening the snap always reaches a single lattice whose neighbourhood holds both A and B is the missing step.

## Numerical evidence

Script: exhibits/c7_fixed_list_check.py; table: exhibits/c7_fixed_list_check.csv.

- One ideal metric per Delone sort, two independent random strains of size p, each Selling-reduced from the same starting basis; W is the matrix between the two reduced bases.
- p = 0.5%, 1%, 2%, 5%, 7.4% and 14.8%, 300 pairs per sort and size (43,200 pairs): W lies in U every time.
- At 7.4%, W differs from the identity in 94 to 189 of 200 pairs for the 16 sorts with a zero Selling parameter; 153 distinct matrices were seen, with entries up to 3.
- At p = 50%, 2,400 pairs: W lies in U every time.
- Control: of 6,328 random unimodular matrices with entries up to 3, 0.41% lie in U, so membership is not a matter of chance.

The evidence is stronger than the theorem: membership holds far beyond any neighbourhood V. A proof at finite strain would need U to contain every matrix between reduced bases of any two metrics reachable by such strains, or a closure property of U under composition along a path.

## Open

- Close the gap above, or find a counterexample (larger strains, starting bases other than the symmetric square root, relabelled reduced bases).
- Count U against bounded searches to entries of 1, 2 and 3 (3,480, 67,704 and 640,824 matrices of determinant +1; both signs of determinant for the comparison).
