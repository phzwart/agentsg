# Outline v4

Reindexing operators are the cosets of a crystal's symmetry within the groupoid of its lattice's reduced cells.

Premise: reindexing is a groupoid-coset problem. Other methods enter as context, to show which guarantees each already has.

## 1. Introduction

1. Sets of lattices from serial work need one common indexing.
2. Photosystem II shows why the geometry makes this hard.
3. Group-coset methods work inside one reduced cell. They reach across a blind face only when a higher sort shared by both sides lies within their Le Page tolerance, at least two steps up for every blind face, and miss it otherwise; Figure 1: real C2 crystals from the PDB near a blind face, where Le Page and the cosym coset method find none of the true operators (the list in exhibits/figure1_candidates.csv; the figure shows 2C90, the entry nearest the median face distance).
4. The groupoid of reduced cells gives every operator, with a guarantee. Before the point group is assigned, as at the start of serial processing, reindexing is a groupoid problem in every crystal system; after assignment it is a group problem with a tolerance, except in P1 and possibly at monoclinic cell-choice walls.

## 2. Background (no claims)

1. The price between two cells: the affine-invariant distance between metric tensors.
2. Group cosets and twin laws.
3. Groupoids and their cosets.
4. Selling and Niggli reduction.
5. The 24 Delone sorts and the faces that join them, as a graph (Delone; Andrews & Bernstein), with a table marking each edge as raising or blind.
6. Related work: NCDist (Andrews & Bernstein), a distance between lattices for database search, which meets the same boundary problem for a distance rather than for operators.

## 3. Methods

1. The tie rule: a tie counts only where the crystal's symmetry forces it.
2. Building the closure of reduced cells.
3. The procedure, in four steps: snap, build the closure, sort by the crystal's symmetry, filter (the tolerances are set in C3).
4. The face-offset generator for test cells on each edge.
5. Baselines, reimplemented from their papers.
6. Real crystals.
7. The PDB census.

## 4. Results

1. **C1.** Reindexing operators are cosets of the crystal's groupoid in the lattice's groupoid; the crystal's symmetry acts freely, so the count is the closure size over its order.
2. **C2.** For a reference cell and a tolerance, every reindexing operator lies in a finite list computed from the reference alone.
3. **C3.** Snapping at twice the tolerance and filtering at the tolerance is sufficient, and the factor of two cannot be dropped.
4. **C4.** At a realistic band the list stays short: a face bound per edge of the Delone graph, with fats, silver behenate and plates as extremes.
5. **C5.** Steps along the Delone graph are of two kinds.
   - A raising edge is a group–subgroup step: the face carries the larger group, and the operators across it are cosets.
   - A blind edge is a groupoid step: both sides keep the same group, and the operator is an arrow between two reduced cells that lies in neither group.
   - A path that mixes both, such as the three double-blind triclinic corners, composes cosets and arrows.
   - No blind-joined pair shares a higher sort one step up (raising face or equal-length link). The nearest shared supersort is two steps up on one side and one on the other (oI via cF, mC via tI or tP, aP 23–24 via oP), three and two for mC 17–21, and none within three steps for aP 22–23. So a group method can recover a blind arrow only at a tolerance of at least two face distances, and the generic triclinic sort is out of reach. The blind cases the baseline does catch come from its Niggli cell-choice transforms, not from a shared supersort.
6. **The fixed list (to do).** Widened far enough, the snap always reaches back, so the fixed list of 6,096 matrices always holds the answer. The result is algebraic: a proof over the Delone graph, with the edge cases as illustration. It contains C2's list for every reference, and costs a fraction of a bounded search to entries of 3.
7. **C6.** The census of the PDB.

## 5. Discussion

1. What the guarantee buys.
2. The open snap bound, which touches only the labels.

## Appendix

1. The proofs.
2. The 6,096 matrices, listed.
3. A worked example for every edge and corner of the Delone graph.

## Supporting information

Code and scripts, referenced by section.

## To do

1. The fixed list of 6,096 as a result: write the proof; illustrate it on every edge and corner case, the extremes (fats, silver behenate, plates) and the triclinic case; count the candidates against bounded searches to entries of 1, 2 and 3; give it a claim number.
2. C5: check at the level of single crystals that a blind pair's two paths up reach the same instance of the shared supersort, and show which Niggli cell-choice transforms give the baseline its catches.
