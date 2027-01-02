# Blind-edge examples against agentsg's own baseline

Script: `agentsg_baseline_edges.py`; output: `agentsg_baseline_edges.txt`. The frames are those of `delone_edge_examples.md`, plus the triclinic case of `c5_triclinic_case.md`.

## Baseline

- The baseline is agentsg's cosym-style coset method (agentsg.cell.ambiguity; a re-implementation of the method of Gildea & Winter 2018).
- It takes coset representatives of the crystal's Laue group in the tolerance metric group of the reference. By design, this includes cell-choice transforms across Niggli boundaries.
- It was run for a P1 crystal, its most generous use, at the package default (2% and 2°) and widened (5% and 5°).
- Frames were reduced with agentsg's Niggli routine.
- The count is the true cosets within 14.8% (3°) that the baseline recovers.

## Result

| Edges | Tolerance | Complete | Partial | None |
| --- | --- | --- | --- | --- |
| Blind (17, plus the triclinic case) | 2%, 2° | 8 | 0 | 10 |
| Blind | 5%, 5° | 8 | 0 | 10 |
| Raising (28) | 2%, 2° | 10 | 15 | 3 |
| Raising | 5%, 5° | 26 | 0 | 2 |

- **Blind faces the baseline catches:** oI S11→S14 (three faces) and S12→S14, mC S17→S21 (two) and S18→S21, and aP S23→S24. Its Niggli cell-choice transforms cover these.
- **Blind faces it misses at both tolerances:** mC S16→S19 and S17→S19 (two), all six aP S22→S23, and the triclinic accidental-zero case. Widening changes nothing there.
- **Raising faces:** widening repairs the partial cases. Two remain missed at both tolerances, the tI→cF faces S05→S02 and S06→S02, which needs a closer look.

## Reading

- The strongest baseline available, your own re-implementation including the cell-choice transforms, misses 10 of the 18 blind cases outright, and no tolerance recovers them.
- These are generic triclinic S22 on all six of its faces, and the centred monoclinic faces into S19.
- Blind faces that coincide with a Niggli boundary are caught by the cell-choice transforms; blind faces that are not Niggli boundaries are missed. That is the sharper version of C5, and it needs checking face by face.
