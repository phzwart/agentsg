# Appendix draft: a worked example for every edge and corner of the Delone-sort graph

Script: `delone_edge_examples.py`; output: `delone_edge_examples.txt`. Exploratory. The graph and the sort numbers are in `delone_graph.md` and the figure `delone_graph.png`.

## Construction, per edge

- **Face cell:** the sort's other classes of Selling parameters take generic values, and the face's class is set to zero.
- **Frames:** A has that class at +2% of a typical Selling parameter, and B at −2%, so B lies beyond the face. Both carry small noise that keeps the sort's equalities.
- **Clean cells only:** values are redrawn until Le Page at 3° finds exactly the expected symmetry on the face and on A, so that no accidental pseudo-symmetry enters.
- **Reduction:** each frame is Selling-reduced on its own.
- **Truth:** the exact list of operators from A's reduced cell to B's within 14.8% (3°).
- **Le Page (re-implemented):** run on A at 3°. The output records whether its group is larger than the sort's symmetry, that is, whether it sees a near-symmetry.

## Result, edges (45 of 45 built)

- **In all 45, the two frames reduce to different cells.** The cheapest true operator costs 0.7 to 9%, inside the band.
- **Blind edges, all 17:**
  - S11→S14 (three faces), S12→S14, S16→S19, S17→S19 (two), S17→S21 (two), S18→S21, S22→S23 (six), S23→S24.
  - Le Page sees no near-symmetry: its group equals the sort's symmetry, in every case.
  - Every true operator lies outside that group. These are the cases that Le Page-based reindexing cannot catch at any cutoff.
- **Raising edges, all 28:**
  - Le Page sees the near-symmetry of the face, with a group larger than the sort's, in every case.
  - The naive candidate list (that group applied to A's reduced cell) still misses operators on some raising edges, but that is an artefact of skipping the conventional-cell step (see `c5_face_case.md`). It is not a miss of a real pipeline.
- **So the split is exact.** Le Page sees a warning on every raising edge and on no blind edge.

## Result, corners (multi-step hops)

- Every pair of faces of a sort that can be zero together was built, with frames in the four sign quadrants.
- **Corners that raise the symmetry:** there Le Page sees it. They give 3 or 4 distinct reduced cells.
  - This includes 12 of the 15 corners of the generic triclinic sort S22. There, two adjacent Selling parameters at zero make the lattice monoclinic (S20).
- **Double-blind corners: exactly 3, all in S22, leading to S24.** These are the pairs of opposite Selling parameters, on disjoint edges of the superbase.
  - Frames near such a corner fall into 3 different reduced cells.
  - Le Page sees nothing.
  - These are the hardest cases on the whole graph: a generic triclinic cell with two opposite Selling parameters both near zero.
- No other sort has a corner where two blind faces meet without a symmetry appearing.

## Still to do for the appendix

- One table row per edge and per corner, with the cells written out.
- A Le Page baseline that includes the conventional-cell step (Le Page 1982; Sauter et al. 2004). The raising edges should then show no misses; this has to be confirmed.
- Centring labels for the sorts against the International Tables.
