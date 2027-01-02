# Five cross-face pairs: reindexed and matched with agentsg

Script: `c2_cross_face_match.py` (mmCIF files from RCSB, folder as argument, not committed); output: `c2_cross_face_match.txt`.

## Pairs

- A comes from the Figure 1 list. B is a same-form deposit on the other side of A's blind face.
- Each pair is the same protein, with matching sequences: 2C90/1AWF, 2IVU/2IVV, 1GHX/1HXE, 7LQL/3GJD, 4I15/6FE3.

## Method

1. Take the cheapest operator between the two Selling-reduced primitive cells within 3°.
2. Carry it back to the conventional C 1 2 1 bases: T = C M_A R M_B⁻¹ C⁻¹, so x_A = T x_B.
3. Pair the protein atoms by chain, residue and atom name.
4. Run agentsg `match_models` (Euclidean normalizer of C 1 2 1, proper operations) on A against T x_B, and on A against B as deposited.

## Result

| Pair | Atoms | Reduced cells differ | T | RMSD reindexed (Å) | RMSD as deposited (Å) |
| --- | --- | --- | --- | --- | --- |
| 2C90 / 1AWF | 2,318 | yes | identity | 1.02 | 1.02 |
| 2IVU / 2IVV | 2,141 | yes | identity | 0.55 | 0.55 |
| 1GHX / 1HXE | 2,309 | yes | identity | 0.72 | 0.72 |
| 7LQL / 3GJD | 3,958 | yes | identity | 0.81 | 0.81 |
| 4I15 / 6FE3 | 5,260 | yes | identity | 0.74 | 0.74 |

- In all five pairs the reduced primitive cells lie on opposite sides of the blind face. The operator between them is the flip R = [[−1, 0, 1], [0, 1, 0], [0, 0, 1]], priced at 1.4–2.9%.
- Carried back to the conventional C2 cells, that flip is the identity. The deposited structures are already on one indexing.
- agentsg's match returns origin (0, 0, 0) with a floating shift along b under 0.01, and a symmetry operation of C 1 2 1, or the normalizer element −x, y, −z, in each case. The all-atom RMSD is 0.55–1.02 Å.

## Reading

- The blind face these crystals sit near is a = b of the C-centred cell.
- Once the twofold axis is known and the cell is written in the C2 setting, the face is invisible: the conventional cell is fixed by the twofold, not by reduction.
- The flip lives only in the reduced primitive cell. It bites where a method works in that cell before the symmetry is assigned, as the baseline runs here did (Le Page on the reduced cell, cosym for a P1 crystal).
- This narrows the Figure 1 claim. The hard cases are hard for indexing in the reduced cell without the crystal's symmetry. A method that first assigns C2 and works in its conventional setting escapes this face.
