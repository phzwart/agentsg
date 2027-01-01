# The Selling closure as a groupoid

Methods, definitions. Exact cells only (author, 2027-01-01); measured cells and the widening follow in a separate section. Definitions and flow of thought, not prose. Drafted 2027-01-01 from the earlier draft (manuscript/selling_reduction, Sections 2 and 3), for the author to check.

## 0. What is cited and what is new (author, 2027-01-01)

- For exact cells the reindexing operators come from earlier work, cited and not derived:
  - the complete list of obtuse superbases for each Voronoi type: Kurlin (2022);
  - the boundary transformations that carry one reduced presentation to another: Andrews & Bernstein (2014); Andrews et al. (2019, 2023).
- New here: the objects and arrows gathered as one structure per lattice, and the explicit set of 6,096 matrices that holds every arrow for every lattice (checked in Lean).
- This keeps the exact case short and lets the paper move on to the widening.

## 1. What a groupoid is

- A set of objects, and arrows between them.
- Every arrow has an inverse.
- Two arrows compose when the end of the first is the start of the second.
- A group is a groupoid with a single object: every arrow starts and ends at that object.
- Cite: Brandt (1927); Higgins (1971).

## 2. The objects: reduced cells

- One object is one reduced cell of the lattice: an obtuse superbase (four vectors summing to zero, all six conorms non-negative) in one labelling.
- It is recorded as its metric tensor G in the basis (a, b, c).
- Labellings that give the same metric tensor count as one object.
- A lattice has 1, 2, 3, 6 or 16 unlabelled obtuse superbases, fixed by which conorms are zero (Kurlin, 2022).
- So the set of objects is finite and known in advance.

## 3. The arrows: changes of basis

- An arrow from G to G' is an integer matrix P of determinant plus or minus one that carries one reduced cell onto the other:

$$P^{\mathsf T} G P = G'$$

- Every arrow is a word of Selling steps taken at zero conorms, followed by a relabelling (Lemma A3 of the earlier draft).
- The Selling steps are the building blocks. An arrow is any such word, usually several steps long.
- A Selling step at a zero conorm is what Andrews and Bernstein call a boundary transformation.

## 4. Two kinds of arrow

- Loops, from G back to G: the symmetries of the lattice, its point group written in that basis (Himes & Mighell, 1987).
  - Some loops only relabel the cell (visible symmetries).
  - Others leave the cell, pass through other reduced cells, and come back (hidden symmetries). Example: the twofold of a monoclinic lattice, Section 7.
- Arrows between two different objects: reindexings.
  - All arrows between two given objects form one coset of the point group (Flack, 1987).
  - Between two objects of different shape, no symmetry relates them. This is the trap: two data sets of one crystal reduce to different cells, related by an operator that is not a symmetry.
- Whether an arrow is a symmetry depends on where it ends, not on which Selling steps it uses. An arrow that returns to the same metric is a symmetry. One that ends on a different cell is a reindexing.

## 5. The closure is connected

- Every reduced cell of the lattice is reached from every other by Selling steps at zero conorms.
- So one reduced cell and the point group fix the whole closure.
- The structure adds nothing beyond the point group and the set of objects (a connected groupoid is equivalent to its group of loops at any object). Say so plainly in the paper.
- The content is computational: the finite set of objects, and the complete list of arrows between them.

## 6. How big

- One lattice: at most 16 unlabelled reduced cells. From one reduced cell there are at most 48 × 16 = 768 arrows (one for each labelled reduced cell).
- The set of 6,096 matrices is the union of the arrows over all 38 zero patterns, 48 × 127. No single lattice needs all of them. It is a bound, and a lookup table for the shortcut (Appendix).
- Which arrows a lattice has depends only on its zero pattern, not on its cell parameters.

## 7. Worked example (from the earlier draft)

- Monoclinic cell: a = 30, b = 40, c = 50 Å, β = 100°. Two zero conorms, at the right angles α and γ.
- Six reduced cells on a ring, each joined to two neighbours by one Selling step.
- Three shapes, two cells each: the three monoclinic cell choices of International Tables (c, a + c, and the third).
- Point group 2/m:
  - the identity and the inversion relabel the starting cell (visible);
  - the twofold and the mirror carry it three Selling steps round the ring to the other cell of the same shape (hidden).
- Two measurements that reduce to neighbouring cells of different shape are related by one Selling step, and by no symmetry.

## 8. How the paper uses it, for exact cells

- Reindexing two cells of one exact lattice means reading off the arrows between their two objects.
- The list is finite (Section 6) and complete by construction, with no search.
- The loops give the lattice symmetries; the other arrows give every reindexing, including those between cells of different shape that no symmetry relates.
- Measured cells, the widening and the price come in the next section.

## 9. Kept to a minimum in the paper

- The word "groupoid" appears once, in this definition. Elsewhere: reduced cells, operators, symmetries, reindexings.
- Proofs go to the appendix; the main text cites them.
- Now also a result in its own right (S10, R1; author, 2027-01-01): operators between reduced cells live on the groupoid, which expands the coset picture.
