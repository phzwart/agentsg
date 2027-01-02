# Edge examples against a bounded unimodular search

Script: `unimodular_edges.py` (entry bounds as arguments, e.g. `python unimodular_edges.py 1 2 3`); output: `unimodular_edges.txt`.

## The generator

- cctbx has one: `scitbx.math.unimodular_generator(range)`.
  - It yields every 3×3 integer matrix with all entries within ±range and determinant +1.
  - `cctbx.sgtbx.find_affine` uses it directly.
  - `cctbx.crystal.reindex` builds reindexing operators from `unit_cell.similarity_transformations` and a double-coset decomposition. Whether that call takes a range argument is not yet checked.
- agentsg has only a fixed set: the 480 finite-order matrices with entries in {−1, 0, 1} in `lattice_symmetry.py`. It has no general generator with a bound.
- cctbx is not installed here, so the generator is re-implemented: `unimodular_matrices(max_entry, det=+1)`.
  - It enumerates rows 0 and 1, then keeps row 2 where row2 · (row0 × row1) = det.
  - Counts: 3,480 matrices at range 1, 67,704 at range 2, 640,824 at range 3.
  - For reference, XDS (Kabsch 1993) forms same-volume cells from index combinations −1, 0, +1: range 1.

## Test

- Cases: the frames of the edge examples plus the triclinic case. Band: 3° (14.8%).
- Truth: exact, with no bound on the entries.
- Acceptance: the band itself. A miss therefore comes from the entry bound alone. This is a more generous acceptance than the 3° and 3% test XDS uses.

## Result (determinant +1 operators)

| Edges | Range 1 | Range 2 | Range 3 |
| --- | --- | --- | --- |
| Blind, 18 cases | complete 18 | complete 18 | complete 18 |
| Raising, 28 cases | complete 17, partial 11 | complete 25, partial 3 | complete 28 |

- The largest entry any true operator needs is 3, on S21→S07 (mC→tP) and S24→S15 (aP→oP).
- Range 2 misses some of those operators. Range 1 misses the S08/S09→S03, S16→S13, S20→S15 and S24→S15 cases as well.

## Reading

- The bounded search catches every blind face at range 1. That includes the ten cases agentsg's coset baseline missed, the triclinic case among them.
- So those misses come from building the candidates from Le Page's twofolds on one reduced cell, not from how large the entries are.
- The bound bites on the raising faces, where operators need entries of 2 and 3.
- No fixed range is known to be enough in advance. Entries of 3 were already needed here, and the needle cells needed 2.
- The closure's list is complete with no range, which is the point C5 should make against Kabsch and cctbx.
