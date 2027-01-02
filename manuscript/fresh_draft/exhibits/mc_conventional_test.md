# mC blind faces in the International Tables C 1 2 1 cell

Script: `mc_conventional_test.py`; output: `mc_conventional_test.txt`.

## Rule

- The conventional cell follows the International Tables rule for C 1 2 1, cell choice 1.
- b lies along the twofold, taken from agentsg's lattice symmetry.
- a and c lie in the net perpendicular to b, and the cell is C-centred: (a + b)/2 is a lattice vector.
- a and c are the shortest such choice, β ≥ 90°, and the cell is right-handed.

## Test

- Frames A and B sit on either side of each mC blind face. Both have exact mC symmetry, and both are written in one common labelled basis.
- The change of conventional cell across the face is T = V_A⁻¹ V_B. The face is a gauge face when T lies in 2/m.
- Each face was tested twice:
  - on its worked example;
  - on 300 random points, with the sort's other classes drawn at random and the face class at ±2% of the typical value.

## Result

| Face | Points used | Gauge | Survives | Ties in the rule |
| --- | --- | --- | --- | --- |
| S16 → S19 | 272 | 272 | 0 | 0 |
| S17 → S19 (face 1) | 277 | 277 | 0 | 0 |
| S17 → S19 (face 2) | 264 | 264 | 0 | 0 |
| S17 → S21 (face 1) | 238 | 238 | 0 | 0 |
| S17 → S21 (face 2) | 233 | 233 | 0 | 0 |
| S18 → S21 | 251 | 251 | 0 | 0 |

- Every worked example, and all 1,535 usable sampled points, are gauge: the conventional cell is the same on both sides.
- The rule never hit a tie, so none of these faces meets a boundary of the rule.
- A point was skipped when a frame was not positive definite, or when its lattice symmetry was not exactly 2/m at 1°.

## Reading

- Under the International Tables rule, every mC blind face tested is a gauge face. This is numerical evidence from sampling, not a proof: a thin set on a face can be missed.
- Once 2/m is assigned and the cell is written as C 1 2 1, no blind face survives in mC. Reindexing there is group theory with a tolerance.
- What remains open is a proof that the rule's boundaries are all raising walls, as opposed to this sampled evidence.
