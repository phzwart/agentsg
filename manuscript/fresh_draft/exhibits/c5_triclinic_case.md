# Triclinic accidental-zero case: what widening Le Page cannot fix

Script: `c5_triclinic_case.py`; output: `c5_triclinic_case.txt`. Exploratory. The baselines were re-implemented from the papers: Niggli reduction (Křivý & Gruber 1976) and Le Page's twofold search (Le Page 1982).

## Setup

- The face cell is aP, 40, 50, 60 Å, with α = 100°, β = 105° and γ = 90° exactly. The zero Selling parameter a·b is accidental: the lattice has only the identity and the inversion. This is sort S23, on the blind triclinic chain of `delone_graph.md`.
- Two frames sit on either side of the face (γ just above and just below 90°), at price t each, with small generic noise. Each frame is Niggli-reduced on its own, as a pipeline does.
- Baseline: the group from Le Page's twofold search on A's Niggli cell, at cutoffs of 3°, 5° and 10°, used as the candidate operators from A's Niggli cell to B's and kept where priced within the band.
- Truth: every operator within the band, by exact enumeration.

## Result

- The two Niggli cells differ at every offset. At t = 1%:
  - A is 39.99, 50.06, 60.04 Å, 79.96, 75.02, 89.64° (all acute, type I);
  - B is 40.05, 49.98, 60.04 Å, 100.00, 105.02, 90.39° (all obtuse, type II).
  This is the Niggli flip at 90°, the instability of Andrews et al. (1980).
- The truth is 2 operators (the reindexing and its product with the inversion). They are priced at about twice t, from 0.36% up to 12%, so they lie within the band at every offset.
- Le Page finds neither of them at 3°, at 5° or at 10°.
  - Widening to 5° does add a spurious twofold (a group of order 4 for a lattice that has 2), and it still does not map A onto B.
  - The missing operator is not a symmetry of anything nearby, so no Le Page cutoff can produce it.
- The widened closure lists both, with prices.

## What it shows, and what it does not

- This is a case that widening Le Page cannot reach: a blind face, with no near-symmetry behind it. It is the benefit that goes beyond the guarantee.
- It shows the failure of reindexing built on Le Page's search. A pipeline that also compares cells by a cell-distance search (NCDist, or the cctbx similarity search) would probably find this operator. Those searches are reported alongside in R5 and have to be tested on the same cases before anything is claimed about them.
- One constructed case. The census (C6) has to say how often real forms sit near such faces.
