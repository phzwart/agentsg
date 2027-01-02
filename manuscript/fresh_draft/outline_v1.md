# Outline v1

Reindexing operators are the cosets of a crystal's symmetry within the groupoid of its lattice's reduced cells.

Premise: reindexing is a groupoid-coset problem. Group cosets cover one reduced cell; the groupoid covers them all. Other methods enter as context, to show which guarantees each already has.

## 1. Introduction

1. Sets of lattices from serial work need one common indexing.
2. Photosystem II shows where the geometry makes this hard.
3. Group-coset methods work inside one reduced cell and miss operators that cross cells.
4. The groupoid of reduced cells gives every operator, with a guarantee.

## 2. Background (no claims)

1. The price between two cells: the affine-invariant distance between metric tensors.
2. Group cosets and twin laws.
3. Groupoids and their cosets.
4. Selling and Niggli reduction.

## 3. Methods

1. The tie rule: a tie counts only where the crystal's symmetry forces it.
2. Building the closure of reduced cells.
3. The procedure: snap at twice the tolerance, build the closure, sort by the crystal's symmetry, filter at the tolerance.
4. The Delone-sort graph and the face-offset generator.
5. Baselines, reimplemented from their papers.
6. Real crystals.
7. The PDB census.

## 4. Results

1. **C1.** Reindexing operators are cosets of the crystal's groupoid in the lattice's groupoid; the crystal's symmetry acts freely, so the count is the closure size over its order.
2. **C2.** For a reference cell and a tolerance, every reindexing operator lies in a finite list computed from the reference alone.
3. **C3.** Snapping at twice the tolerance and filtering at the tolerance is sufficient, and the factor of two cannot be dropped.
4. **C4.** At a realistic band the list stays short: a face bound per edge of the Delone graph, with fats, silver behenate and plates as extremes.
5. **C5.** The blind-face map: 17 of 45 edges are blind, in the aP, mC and oI sorts, with three double-blind triclinic corners.
6. **C6.** The census of the PDB.

## 5. Discussion

1. What the guarantee buys.
2. The cost of checking against a bounded search.
3. The open snap bound, which touches only the labels.

## Appendix

1. The proofs.
2. The fixed list of 6,096 matrices as a shortcut.
3. A worked example for every edge and corner of the Delone graph.

## Supporting information

Code and scripts, referenced by section.
