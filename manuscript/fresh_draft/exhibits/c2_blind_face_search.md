# Real C2 crystals near a blind face

Script: `c2_blind_face_search.py`; output: `c2_blind_face_search.txt`. Source: the agentsg PDB cell snapshot (Zenodo 10.5281/zenodo.22986222), all 22,465 entries in C 1 2 1.

## Method, per entry

1. Take the primitive cell and Selling-reduce it.
2. For each class of nonzero conorms, form the face cell with that class at zero.
3. Call the face blind when its lattice symmetry order equals the cell's (4 for mC).
4. Take the face distance d as the price from the cell to that face cell. This is an upper bound on the distance to the face.
5. Keep the entry if a blind face lies within half the 3° band (7.4%), so that the mirrored cell falls within the band, and Le Page at 3° on the reduced cell finds no twofold beyond the mC group.

## Result

- 2,831 entries lie within 7.4% of a blind face.
- 2,186 of these (about one C2 entry in ten) have no spare Le Page twofold.
- The closest are within hundredths of a percent of the face.
- Many of the top entries have a ≈ b. In a C-centred cell, a = b makes one conorm of the primitive cell vanish, with no symmetry gained.
- Repeated crystal forms appear several times (for example 93 × 61 × 118 Å, β ≈ 103°).

## Not yet checked

- Which Delone edge each entry sits on.
- That a frame across the face is missed by the cosym-style baseline, and found by the closure.
- Deduplication by crystal form.
