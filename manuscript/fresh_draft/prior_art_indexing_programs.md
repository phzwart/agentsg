# Prior art: lattice choice and reindexing in the integration programs

Read 2027-01-01, from fetched accounts of the full texts (check exact wording before quoting).

- **MOSFLM** (Powell 1999, doi:10.1107/S0907444999009506; Powell, Johnson & Leslie 2013, doi:10.1107/S0907444912048524)
  - Reduces the cell (Kim 1989), then scores all 44 lattice characters of International Tables A by a distortion penalty.
  - Refines solutions with penalty below 50; a correct solution typically scores below 20.
  - Pseudosymmetry rule: a solution whose rmsd exceeds 1.3 times the P1 rmsd is probably pseudosymmetric.
  - Indexing ambiguities are left to POINTLESS.
- **DENZO** (Otwinowski & Minor 1997, doi:10.1016/S0076-6879(97)76066-X; IT F ch. 11.4)
  - IT A reduction, then the 44 matrices; prints a distortion-index table over the 14 Bravais lattices and makes no choice itself.
  - Symmetry is confirmed only from intensities in SCALEPACK.
- **XDS** (Kabsch 1993, doi:10.1107/S0021889893005588; Kabsch 2010, doi:10.1107/S0907444909047374)
  - Declines to fix one reduced cell first, because that is unstable.
  - Builds a database of same-volume cells from a seed cell, with index combinations −1, 0, +1; scores each of the 44 characters by a quality index summing violations of its equalities and inequalities; accepts within 3° and 3%.
  - Reindexing is a 12-integer REIDX transform. **This is the closest prior art to the closure of reduced cells and to C5; cite it there.**
- **POINTLESS** (Evans 2011, doi:10.1107/S090744491003982X)
  - Highest lattice symmetry within 2° (and the matching length tolerance).
  - Alternative indexings are the lattice-group operators outside the point group, the same setting as merohedral twinning: the coset idea in practice, before Gildea & Winter 2018.
  - Evans 2006 (the original POINTLESS paper) not yet checked.
- **Boundaries:** Andrews & Bernstein 2014 (doi:10.1107/S1600576713031002) map the 44 characters onto Niggli boundary polytopes and read the XDS quality index as an L1-type distance to them; lattice searches near boundaries give false positives or miss candidates.

Next: reimplement Kabsch's −1/0/+1 cell database from the 1993 paper and run it on the blind edges, especially the six aP S22→S23 faces.
