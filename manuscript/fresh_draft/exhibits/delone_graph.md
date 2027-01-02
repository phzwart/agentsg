# The Delone-sort graph and its blind faces

Script: `delone_graph.py`; output: `delone_graph.txt`. Built from scratch and exploratory.

## Method

- A pattern on the six Selling parameters is a set of zeros plus classes of equal values. For generic values it gives a metric, and that metric's symmetry H is found by exact enumeration.
- A pattern is a Delone sort when its equalities are exactly those H forces. Sorts are counted once per lattice, over all of that lattice's obtuse superbases, because one lattice with zeros has several superbases with different zero patterns.
- The count comes out at 24, Delone's number, which checks the construction.
- Edges: from a sort, set one class of Selling parameters to zero. The face is a reduction boundary reached without breaking the sort's symmetry.
  - A raising edge is one where the face has more symmetry. Le Page's twofolds see it.
  - A blind edge is one where the face has the same symmetry order. Cells near it reduce to different cells, and no near-twofold flags the change.

## Result

- 45 edges, of which 17 are blind and 28 raising.
- Symmetry orders: 48 (three sorts, the cubic ones), 24 (one, hexagonal), 16 (three, tetragonal), 12 (two, rhombohedral), 8 (six, orthorhombic), 4 (six, monoclinic), 2 (three, triclinic). These match Delone's distribution.

| Sort | Order of H | Zeros | Equal classes | Faces | Blind faces |
| --- | --- | --- | --- | --- | --- |
| S22 (triclinic, no zeros) | 2 | 0 | all distinct | 6 | 6, to S23 |
| S23 (triclinic, one zero) | 2 | 1 | all distinct | 5 | 1, to S24 |
| S17 (monoclinic, centred) | 4 | 0 | 2 2 1 1 | 4 | 4, to S19 and S21 |
| S16 (monoclinic, centred) | 4 | 0 | 2 2 1 1 | 4 | 1, to S19 |
| S18 (monoclinic, centred) | 4 | 1 | 2 1 1 1 | 3 | 1, to S21 |
| S20 (monoclinic primitive) | 4 | 2 | all distinct | 3 | 0 |
| S11 (orthorhombic) | 8 | 0 | 2 2 2 | 3 | 3, to S14 |
| S12 (orthorhombic) | 8 | 1 | 2 2 1 | 1 | 1, to S14 |
| Tetragonal, hexagonal, rhombohedral, cubic | — | — | — | — | 0 |

## Reading: the problematic hubs

1. **Triclinic, S22 → S23 → S24.** This is the largest hub. Every reduction boundary of a generic triclinic cell is blind (6 of 6), and blind faces chain over three sorts, so a cell can cross two blind faces within the band. The reduced cell is the only frame there is, so every flip is a reindexing that no symmetry search can flag. This is the Niggli instability (Andrews et al. 1980), here located on the graph.
2. **Centred monoclinic, above all S17.** All four of its faces are blind. The monoclinic primitive sort S20 has none, which confirms the hand finding in `c5_face_case.md` that near mP every extra zero raises the symmetry. The trouble near monoclinic lies in the centred sorts: the choice of a and c in the plane perpendicular to the twofold is fixed by reduction, not by symmetry, so it can flip unseen.
3. **Orthorhombic S11 and S12 → S14.** These faces are blind by symmetry order, but the twofold axes fix the conventional orthorhombic cell. A pipeline that standardises to the conventional cell is therefore probably safe there. That is to be checked, not assumed.
4. **Tetragonal and higher** have no blind faces. Every boundary there raises the symmetry, and Le Page sees it.

## What it means for the Le Page result

- The hubs are where Le Page-based reindexing can fail without any near-symmetry warning: triclinic cells anywhere, centred monoclinic cells (S17 most of all), and possibly the two orthorhombic sorts.
- Synthetic problem cases should be built on these blind faces, above all where two of them meet (the S22 → S23 → S24 chain).
- The census can test this directly: at-risk forms should concentrate in these sorts.
- Centring labels for S16 to S19, S21 and S11 to S14 are inferred (primitive sorts must have the forced zeros) and still need a check against the International Tables.
