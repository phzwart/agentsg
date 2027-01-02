# Perturbed C2 cells read as P1: the Niggli cell flips

Script: `p1_perturb_niggli.py`; output: `p1_perturb_niggli.txt`.

## Method

- Crystals: 2C90, 2IVU and 1GHX, from the Figure 1 list.
- The primitive metric is perturbed by an exact affine-invariant distance p = 0.5%, 1% or 3%: 200 seeded random directions each.
- Each perturbed metric is Niggli-reduced with agentsg's routine (Grosse-Kunstleve, Sauter & Adams 2004). The Niggli cell is the conventional P1 cell.
- K records the P1 axes in terms of the deposited C2 axes.

## Four P1 cells per crystal, in two pairs

| Side of a = b | P1 cell (2IVU, 0.5%) | Niggli type | K columns (P1 axes in C2 axes) |
| --- | --- | --- | --- |
| a < b | 50.5, 50.6, 78.8 Å, 98.0°, 97.8°, 90.2° | II (all obtuse) | (a−b)/2, (a+b)/2, c, or the same up to 2_b and −1 |
| a > b | 50.5, 50.6, 78.7 Å, 82.0°, 82.1°, 89.9° | I (all acute) | −(a−b)/2, −(a+b)/2, c, or the same up to 2_b and −1 |

- **Within one side** the two K differ by swapping the two 50 Å axes with −1. That is the twofold, a lattice symmetry the reduced cell ties exactly. Noise picks either one at random, about half and half.
- **Across the face** the P1 cells differ by diag(−1, −1, 1): (h, k, l) → (−h, −k, l), equivalently (h, k, −l) with Friedel.
  - In the C2 axes this is the identity. In P1 it is a real reindexing, outside the P1 Laue group −1.
  - The Niggli cell switches from type II (α, β ≈ 98°) to type I (α, β ≈ 82°), with γ at 90°. The blind face, seen in P1, is the Niggli type I/II boundary at γ = 90°.

## How often each side appears

| Crystal (face distance) | 0.5% | 1% | 3% |
| --- | --- | --- | --- |
| 2IVU (0.025%) | 110 / 90 | 103 / 97 | 118 / 82 |
| 1GHX (~0.9%) | 0 / 200 | 12 / 188 | 70 / 130 |
| 2C90 (2.85%) | 200 / 0 | 200 / 0 | 193 / 7 |

Counts are a < b / a > b, out of 200 perturbations.

## Reading

At the P1 stage a crystal of one form, measured with ordinary noise, comes out in one of four Niggli cells:

- two related by the lattice's own twofold, which Le Page sees;
- two related by the type I/II flip, which is blind.

How often each appears is set by the distance to the face. Once 2/m is assigned and the cell is written in the C2 setting, all four become one cell, as the theory in `../theory_symmetry_adapted.md` says.
