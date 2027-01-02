# Proof: the International Tables C 1 2 1 cell changes only where the symmetry rises

Theory note, 2027-01-01. Replaces the numerical evidence of `exhibits/mc_conventional_test.md` with an argument. Part A has an exact check (`exhibits/mc_it_rule_ties.py`); parts B and C are short enough to read. To be checked by the author. The reading of the International Tables rule in the Setting section still has to be confirmed against the text of Vol. A.

## Setting

A lattice L of Bravais type mC, with its twofold axis known and imposed (the snapped metric), has three ingredients.

- b: the primitive lattice vector along the twofold.
- N: the net of lattice vectors perpendicular to b, a two-dimensional lattice.
- K: the centring class. It is the class of N modulo 2N whose vectors k make (b + k)/2 a lattice vector.

Then

$$L = \mathbb{Z} b + N + \mathbb{Z}\,(b + k)/2, \quad k \in K$$

The International Tables rule for C 1 2 1, cell choice 1, as used here, has three steps.

1. a is the shortest vector of K.
2. c is the shortest vector of N that completes a to a basis of N, signed so that a·c ≤ 0 (β ≥ 90°).
3. b is signed for a right-handed cell.

The rule reads only |b|, the metric of N and the class K. All three vary continuously with the lattice on the mC stratum. So the conventional basis is locally constant wherever each step has a unique answer. Parts A and B find where it does not. Part C shows that each such place is a wall where the symmetry rises.

## Part A: the shortest vector of a centring class

Take a Gauss-reduced basis (u, v) of N and scale so that |u|² = 1.

$$|i u + j v|^2 = i^2 + 2 i j r + j^2 q$$

Here q = |v|², r = u·v, with q ≥ 1 and |r| ≤ 1/2. The three nonzero classes of N modulo 2N are (i, j) ≡ (1, 0), (0, 1), (1, 1).

- **Class (1, 0):** ±u is strictly shortest everywhere on the reduced domain.
- **Class (0, 1):** ±v is strictly shortest everywhere.
- **Class (1, 1):** the shortest are ±(u + v) or ±(u − v). Every other vector of the class is strictly longer than both. The only tie is

$$|u + v| = |u - v| \iff r = 0$$

Each comparison is linear in (q, r). It is positive on the domain when its coefficient on q is nonnegative and it is positive at the vertices. The script checks every class vector with |i|, |j| ≤ 9 this way, in exact rational arithmetic, and all claims hold. Outside that box the bound

$$|i u + j v|^2 \ge i^2 - |i j| + j^2 q$$

already exceeds the competitor's length.

- For class (1, 0), it is at least (i² + j²)/2, well above 1.
- For class (0, 1), subtracting q leaves at least i² − |i| when |j| = 1, and at least (3/4) j² − 1 when |j| ≥ 3.
- For class (1, 1), subtracting 2 + q, which bounds both competitors, leaves at least i² − |i| − 2 when |j| = 1, and at least (3/4) j² − 3 when |j| ≥ 3.

All of these are positive outside the box. So step 1 of the rule is unique except at r = 0 in class (1, 1).

## Part B: the completing vector and its sign

For a fixed primitive a in N, the vectors completing a to a basis of N are exactly ±(c₀ + n a), with n an integer. The squared length of c₀ + n a is a strictly convex quadratic in n. Two minimisers can only be neighbours, so the tie is |c| = |c ± a|. With a·c ≤ 0 this reads

$$2\, a \cdot c = -|a|^2$$

The sign convention has one more tie, where a·c = 0 (β = 90°). These two are the only places where step 2 is not unique.

## Part C: every tie raises the symmetry

In each case, a reflection σ fixes b, maps N onto itself and keeps the centring class. So it maps L onto itself, and 2/m grows to a group of order 8 (mmm).

1. **Part A's tie, r = 0 in class (1, 1):** σ fixes u and b and sends v to −v. It is an isometry because u ⊥ v and both are ⊥ b. It swaps u + v and u − v, both in K. It sends (b + u + v)/2 to (b + u + v)/2 − v, which lies in L.
2. **Part B's length tie, 2a·c = −|a|²:** σ sends a to −a, c to c + a, and fixes b. It is an isometry: |c + a| = |c|, and (−a)·(c + a) = −a·c − |a|² = a·c. It keeps K, since −a ≡ a modulo 2N. It sends (b + a)/2 to (b + a)/2 − a, which lies in L.
3. **Part B's sign tie, a·c = 0:** σ sends a to −a and fixes c and b. The checks are the same as in case 2.

## Statement

On the mC stratum, the International Tables C 1 2 1 cell is locally constant except on walls where the lattice symmetry rises to order 8 or more.

**Consequence.** A blind Delone face keeps 2/m on both sides. Consider a crossing at a point that lies on none of these walls. The conventional cell is the same on both sides, so the reindexing written in that cell lies in 2/m: the face is a gauge face. Where a blind face meets a wall, the lattice there is orthorhombic or higher. The ambiguity is then a coset of 2/m in that larger group, a pseudo-merohedral case handled by the snapped group.

So, once 2/m is assigned and the International Tables cell is used, reindexing in mC is group theory with a tolerance. The six sampled faces of the numerical test agree with this.

## Rule adopted for the paper (author, 2027-01-01)

The paper uses the standard space-group setting C 1 2 1, cell choice 1, C-centred: the rule proved here. Within that setting, the metric tie-break (a shortest in the centring class, c shortest completing the basis, β ≥ 90°) is ours, because the standard setting fixes the centring but not which C-cell to take. It has to be stated in Methods as the convention used.

## Scope correction (2027-01-01, after a literature check)

The rule proved here is the standard setting C 1 2 1, cell choice 1, with a taken shortest in the centring class. The International Tables conventional cell for centred monoclinic lattices, as stated by Mighell (2003, doi:10.1107/S0108768103002829), is different. a and c are the two shortest translations in the net perpendicular to b, and β is non-acute, so the cell is C- or I-centred, whichever results. Grimmer (1975) gives the connection between the 13 centred-monoclinic reduced-cell types and the conventional cell.

Under that rule the cell switches between C and I at boundaries of the two-dimensional reduction of the net. At least one such boundary looks symmetry-neutral (|u + v| = |v| with the centring class on u + v: the net mirror does not keep the class). That would be a wall where the conventional cell changes with no symmetry gain, even after 2/m is assigned. The proof above does not cover this rule; it needs its own analysis.

## Assumptions to check

1. The reading of the International Tables rule in the Setting section. In particular, whether Vol. A states "shortest" for a and c in cell choice 1, or gives a different tie-break, such as the reduced-cell transformation of the 44 lattice characters.
2. The twofold is exact along the path (the snapped metric), so that b, N and K move continuously.
3. Part A relies on the Gauss-reduced basis of N. Where that basis is not unique (q = 1 or |r| = 1/2), the classes are relabelled, but the shortest vector of each class is intrinsic, so the conclusion holds.

## Check against the International Tables text (2027-01-01)

International Tables Vol. A, §2.2.16.5 (Selection of monoclinic cell), gives three ways to choose a monoclinic cell.

1. Cell choice 1 fixed by the axes of the crystal's faces, whatever the lengths, which may give a non-reduced cell.
2. The reduced mesh: the two shortest translations in the plane normal to b, labelled a and c in either order, which lands on any of the three cell choices.
3. A cell chosen on special grounds, explained in the description of the structure.

The section gives no rule for choosing a and c among the several C-centred cells of cell choice 1; the shortest-vector criterion belongs to the reduced mesh only. So the Tables do not fix the tie-break used here. The rule of this note (a shortest in the centring class, c shortest completing the basis, β ≥ 90°) is a metric convention within cell choice 1, as Methods item 2 of the outline states. The conventional cell of Mighell (2003), built on the reduced mesh, is a different convention and can be I-centred; the proof does not cover it.
