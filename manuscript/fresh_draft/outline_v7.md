# Outline v7

Reindexing operators are the cosets of a crystal's symmetry within the groupoid of its lattice's reduced cells.

Premise: reindexing is a group-coset problem wherever a lattice symmetry fixes the basis, whether assigned to the target or found from a cell's own metric. The groupoid of reduced cells covers the rest: triclinic lattices, cells kept in their reduced form, and cells whose symmetry the tolerance misses. Other methods enter as context, to show which guarantees each already has.

## 1. Introduction

1. Reindexing brings data sets of one crystal onto a common indexing, between rotation data sets and, in serial crystallography, between thousands of frames indexed one by one, often before the point group is known.
2. Where a lattice symmetry fixes the basis, the ambiguities are cosets of a group: the symmetry may be assigned to the target, or found from a frame's own metric even while its point group is unknown, and the International Tables convention then gives each cell the same conventional basis.
3. Where the basis comes from reduction alone, it jumps. Near a reduction boundary that keeps the lattice symmetry, cells of one crystal form reduce to different cells, with angles several degrees apart and no near-symmetry to flag the relation (Figure 1: a real C2 form from the PDB, 2IVU, simulated as a serial series in P1, splits into two Niggli clusters related by the change of cell across such a boundary; after 2/m is assigned the clusters coincide). This is the case for every triclinic lattice, for cells kept in their reduced form, and for cells whose symmetry the tolerance misses.
4. Group-coset methods that work inside one reduced cell reach across a boundary that keeps the symmetry only when a Delone sort of higher symmetry, shared by both sides, lies within their Le Page tolerance, at least two steps up for every such boundary, and miss it otherwise.
5. The groupoid of reduced cells gives every operator in these cases, with a guarantee. Whether this changes any structure in the PDB is left open; what the census can show is how many deposited forms sit close enough to such a boundary to split a serial series.

## 2. Background (no claims)

1. The price between two cells: the affine-invariant distance between metric tensors.
2. Group cosets and twin laws.
3. Groupoids and their cosets.
4. Selling and Niggli reduction. A cell is Selling-reduced when the six Selling parameters of its superbase (the negated scalar products of the four superbase vectors) are all nonnegative.
5. Definition of a boundary. A Selling-reduced cell has six Selling parameters, each zero or positive. Some of them are forced equal by the lattice symmetry; such a set is called a class. A reduction boundary is the set of Selling-reduced cells in which the parameters of one class are exactly zero. A cell on a boundary can be changed by an arbitrarily small amount so that those parameters turn negative; Selling reduction then changes the basis, so two cells close to each other on opposite sides of a boundary have different reduced cells. The lattice symmetry of a cell on the boundary is compared with that of the cells on either side: it is either larger or the same.
6. The 24 Delone sorts and the boundaries that join them, as a graph (Delone; Andrews & Bernstein), with a table marking, for each boundary, whether the lattice symmetry rises across it or stays the same.
   - Figure 2: the Delone graph, sorts of one Bravais type boxed, boundaries where the symmetry rises or stays the same, equal-length links dotted (done).
   - Table 1: the 45 boundaries, the sorts each joins, class size, and whether the symmetry rises or stays the same (17 keep it, 28 raise it).
7. Equal-length links. Besides boundaries, the graph carries a second relation between sorts: two classes of Selling parameters become equal, the lattice symmetry rises, and the reduced cell stays the same. These links are not boundaries. There are 33 of them, joining 20 pairs of sorts (for example oP 15 to tP 07, mP 20 to oC 13, aP 24 to mC 21).
   - Shown as dotted lines in Figure 2.
8. Related work: NCDist (Andrews & Bernstein), a distance between lattices for database search, which meets the same boundary problem for a distance rather than for operators.

## 3. Methods

1. Ties: two candidate operators are treated as equal in price only where the crystal's symmetry forces the equality; any other near-equality is broken by the price.
2. Conventions: International Tables standard settings; for centred monoclinic, C 1 2 1, cell choice 1, with a shortest in the centring class, c shortest completing the basis, and β ≥ 90° (International Tables Vol. A; the rule for choosing between the C and I settings of a centred monoclinic lattice, Mighell 2003; the lattice characters of the reduced cells, Grimmer 1975). The tie-break between equally short vectors is a metric convention of this paper, stated here.
3. Building the closure of reduced cells.
4. Transfer of a lattice symmetry to a cell without one: the twofold (or higher symmetry) found from the cell's own metric by Le Page's search at the tolerance, imposed on the metric, and the conventional basis built by the rule of item 2.
5. The procedure, in four steps: snap, build the closure, sort by the crystal's symmetry, filter (the tolerances are set in C3).
6. The face-offset generator for test cells on each edge.
7. Baselines, reimplemented from their papers.
8. Real crystals.
9. The PDB census.

## 4. Results

1. **C1.** Reindexing operators are cosets of the crystal's groupoid in the lattice's groupoid; the crystal's symmetry acts freely, so the count is the closure size over its order.
   - Figure 3: a worked closure, the reduced cells of one lattice and the arrows between them (the monoclinic ring of six cells); it also shows C2's finite list.
2. **C2.** For a reference cell and a tolerance, every reindexing operator lies in a finite list computed from the reference alone.
3. **C3.** Snapping at twice the tolerance and filtering at the tolerance is sufficient, and the factor of two cannot be dropped.
   - Figure 4: a case where snapping at the tolerance misses an operator and snapping at twice the tolerance finds it (PSII).
4. **C4.** At a realistic band the list stays short. For each boundary of the Delone graph, the number of operators in the list has an upper bound; the extreme cases are cells with one axis much longer than the other two (crystals of long-chain fats, silver behenate) and plate-like cells.
   - Figure 5: list length against band for every boundary, with the extreme cells marked (waits on the formal test of C4).
5. **C5.** Steps along the Delone graph are of two kinds.
   - Across a boundary where the symmetry rises, the step is group–subgroup: the boundary carries the larger group, and the operators across it are cosets.
   - Across a boundary where the symmetry stays the same, the step is a groupoid step: both sides keep the same group, and the operator is an arrow between two reduced cells that lies in neither group.
   - A path that mixes both, such as the three triclinic corners where two symmetry-keeping boundaries meet, composes cosets and arrows.
   - No two sorts joined by a symmetry-keeping boundary share a sort of higher symmetry one step up (a boundary where the symmetry rises, or two lengths becoming equal). The nearest shared sort of higher symmetry is two steps up on one side and one on the other (oI via cF, mC via tI or tP, aP 23–24 via oP), three and two for mC 17–21, and none within three steps for aP 22–23. So a group method can recover such an arrow only at a tolerance of at least two boundary distances, and the generic triclinic sort is out of reach.
   - Table 2: for each pair of sorts joined by a symmetry-keeping boundary, the nearest shared sort of higher symmetry and the number of steps up on each side.
6. **C6.** Once a lattice symmetry is fixed on either side, by assignment to the target or by transfer from a cell's own metric, a boundary that keeps the lattice symmetry leaves the conventional cell unchanged in the International Tables standard setting, so the remaining ambiguities are cosets of a group. Triclinic lattices are the exception: there the conventional cell is the reduced cell, and the change of cell across such a boundary stays.
   - mC, in C 1 2 1, cell choice 1: proof written, to be checked; consistent with 1,535 sampled points on the six mC boundaries and with all 447 pairs of PDB deposits on opposite sides of a boundary, whose operator in the C2 setting lies in 2/m.
   - oI: the three axes are fixed by the symmetry, so only the labelling is a metric choice; proof written, to be checked.
   - A P1 frame against an assigned C2 target: 13 deposited forms, 200 frames each at strains from 0.5% to 5%. With the frame's twofold transferred, the map lies in 2/m in every frame where one twofold was found up to 3% strain, and in all but one frame at 5%. Comparing Niggli cells directly with the target's group fails in 78 to 102 of 200 frames of 2IVU at every strain, and in more frames of other forms as the strain grows.
   - The limit is the tolerance: at 5% strain the Le Page search finds no twofold in 36 to 61 frames of 200, and these fall back to the groupoid.
   - Table 3: by Bravais type (mC, oI, aP), what the operator across a symmetry-keeping boundary becomes once the symmetry is fixed, and the evidence for each, including the P1-against-C2 test.
7. **C7 (to do). The fixed list.** Widened far enough, the snap always reaches back, so the fixed list of 6,096 matrices always holds the answer. The result is algebraic: a proof over the Delone graph, with the edge cases as illustration. It contains C2's list for every reference, and costs a fraction of a bounded search to entries of 3.
   - Table 4: the 6,096 set against perturbed pairs by sort and strain, and against bounded searches to entries of 1, 2 and 3.
8. **C8.** The census of the PDB: how many deposited crystal forms sit within reach of a boundary that keeps the lattice symmetry, that is, how exposed a serial series of each form would be when processed in its reduced cells. No claim is made about the deposited structures themselves.
   - Figure 6: distance of deposited entries to the nearest symmetry-keeping boundary, by Bravais type, triclinic shown separately.
   - Table 5: entries within 0.5%, 1%, 3% and 7.4% of such a boundary, and the median distance, by Bravais type (done).

## 5. Discussion

1. What the guarantee buys.
2. Where group methods already succeed across a symmetry-keeping boundary: the cases the Le Page baseline catches come from its Niggli cell-choice transforms, not from a shared sort of higher symmetry.
   - Optional table, after the C5 single-crystal check: the cases the Le Page baseline catches and the Niggli cell-choice transform behind each.
3. The open snap bound, which touches only the labels.

## Appendix

1. The proofs, including the mC rule of C6 by reduction of the net normal to the twofold (related work on two-dimensional lattices: Kurlin 2022; Bright, Cooper & Kurlin 2023).
2. The 6,096 matrices, listed.
3. A worked example for every edge and corner of the Delone graph.

## Supporting information

Code and scripts, referenced by section: every figure's and table's build script, the per-entry census, the C2 method-outcome tables, and the structure matches across boundaries.

## To do

1. C7: proof written for small strain (theory_fixed_list.md); the finite-strain step is open. Numerical check: every operator in 43,200 perturbed pairs up to 14.8%, and 2,400 at 50%, lies in the 6,096 set. Still to do: close the gap or find a counterexample; count against bounded searches to entries of 1, 2 and 3.
2. Figure 1: done (exhibits/figure1.png, built by figure1_2ivu.py). The 2C90 figure is kept as figure1_2c90.png.
3. C8: census as exposure done (exhibits/census_exposure.md). Still to do: deduplicate by crystal form; relate distance to the spread of a real serial series.
4. C5: check at the level of single crystals that the two paths up from a pair joined by a symmetry-keeping boundary reach the same instance of the shared sort of higher symmetry, and show which Niggli cell-choice transforms give the baseline its catches. Not started.
5. C6: the author's check of the mC and oI proofs; numerical check of the four oI edge cases; the P1-against-C2 test extended to oI targets and to a triclinic target, where transfer has nothing to transfer.
