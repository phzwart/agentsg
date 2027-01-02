# Proof: the conventional oI cell is unchanged across a boundary that keeps the symmetry

Theory note, 2027-01-01, for claim C6. To be checked by the author.

## Setting

A lattice L of Bravais type oI, with its point symmetry mmm imposed (the snapped metric), has three mutually perpendicular twofold axes. On each axis lies a primitive lattice vector; call the three vectors e1, e2, e3, with lengths l1, l2, l3.

The conventional I cell is the basis (e1, e2, e3). The lattice is

$$L = \mathbb{Z} e_1 + \mathbb{Z} e_2 + \mathbb{Z} e_3 + \mathbb{Z}\,(e_1 + e_2 + e_3)/2$$

Each ei is fixed by the symmetry up to sign: it is the shortest nonzero lattice vector on the i-th twofold axis. So the conventional cell is determined by three choices only.

1. Which axis is called a, which b and which c.
2. The sign of each vector.
3. Nothing else: no choice among several vectors on an axis, and no choice of a centring class, as there is in mC.

## The labelling

The International Tables standard setting assigns the labels a, b, c in one of two ways.

- In a space group whose symbol singles out its axes (for example Imma, Ibam), the labels are fixed by the operators: which axis carries which glide or screw. This is a property of the space group, and it does not change as the metric varies.
- In a space group whose symbol treats the three axes alike (I222, I212121, Immm), the labels are free, and a metric rule picks them, l1 < l2 < l3 in the reduced-cell convention.

In the first case the labelling is constant on the whole oI stratum. In the second it is constant wherever the three lengths are distinct. Two lengths are equal only where the lattice becomes tetragonal, which raises the symmetry from mmm to 4/mmm.

## The argument

Let g be the operator across a reduction boundary that keeps the symmetry, and let A and B be cells of one crystal on either side, close to the boundary. Carry g into the conventional cell as in the theory note on symmetry-adapted bases:

$$T = P_A \, g \, P_B^{-1}$$

Here P_A and P_B take the reduced cells to the conventional cells.

1. The vectors e1, e2, e3 depend continuously on the metric on the oI stratum: each is the shortest lattice vector on an axis, and the axes move continuously with the metric.
2. The labelling is locally constant on a boundary that keeps the symmetry, because on that boundary the symmetry stays mmm and no two lengths are equal.
3. The sign convention (a right-handed cell) is also locally constant.

So the conventional bases of A and B tend to the same basis of the same lattice as A and B approach the boundary from either side, whereas the reduced bases of A and B differ by g. The two conventional indexings therefore differ by a lattice symmetry that keeps the labelling, which is a sign change of the axes. Every such sign change lies in mmm:

$$T \in mmm$$

For a crystal whose point group is a subgroup of mmm, T lies in the Laue group mmm, so it relates two indexings that are equal in intensity up to Friedel pairs. No reindexing is needed after assignment.

## Where the conventional cell does change

Only where one of the three steps has no unique answer:

- two lengths equal (l_i = l_j): the symmetry rises to tetragonal;
- a vector on an axis not unique: impossible, since the shortest lattice vector on a line is unique up to sign.

Both are places where the symmetry rises, not boundaries that keep it.

## Difference from mC

In mC only b is fixed by the symmetry. The vectors a and c are chosen by length among several candidates in the net perpendicular to b, so the mC proof has to find the ties of those length comparisons (theory_mc_it_rule.md). In oI all three basis vectors lie on symmetry axes, and the only metric choice left is the labelling.

## Open

- Confirm the labelling rule for the space groups of type oI against the text of International Tables Vol. A.
- Numerical check: the four oI symmetry-keeping edge cases (oI 11 to 14 and oI 12 to 14) should give T in mmm.
