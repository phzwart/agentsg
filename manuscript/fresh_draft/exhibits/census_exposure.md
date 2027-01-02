# C8: exposure of deposited crystal forms to a boundary that keeps the lattice symmetry

Script: `census_exposure.py`; per-entry output: `census_exposure.csv`; summary: `census_exposure_summary.csv`. Source: the agentsg PDB cell snapshot (Zenodo 10.5281/zenodo.22986222), 206,214 entries; 16 skipped (cells in rhombohedral axes, or not positive definite).

## Method, per entry

1. Primitive cell from the conventional cell and the centring letter, Selling-reduced.
2. Selling parameters split into zeros and classes of equal value, up to the rounding of the deposited cell.
3. For each class, the boundary cell with that class set to zero, and its distance d (price from the cell to the boundary cell, an upper bound on the distance to the boundary).
4. Whether the boundary keeps or raises the symmetry is read from the pattern (zeros, classes, class set to zero), classified once per pattern on an ideal cell with the Delone-graph machinery.
5. Exposure of the entry: the smallest d over boundaries that keep the symmetry.

A serial series of the form whose cells scatter by about d reaches across the boundary in P1.

## Result (entries, not deduplicated by crystal form)

| Bravais type | entries | within 0.5% | within 1% | within 3% | within 7.4% | median d (%) |
|---|---|---|---|---|---|---|
| aP | 8,522 | 1,402 | 1,918 | 2,870 | 4,434 | 6.75 |
| mC | 21,484 | 301 | 509 | 1,294 | 2,705 | 40.29 |
| mI | 950 | 9 | 15 | 35 | 87 | 29.46 |
| mB | 36 | 0 | 0 | 12 | 13 | 69.67 |
| oI | 5,044 | 73 | 130 | 345 | 786 | 28.10 |

- Symmetry-keeping boundaries occur in aP, the centred monoclinic settings and oI, as the Delone graph says. A handful of entries of other types (one to five each in cI, hR, oC, oP, tI, tP) show one, from equalities of the deposited cell that are not forced by its symmetry; they lie far from the boundary (median above 30%).
- Over the whole snapshot, 2,573 entries lie within 1% of such a boundary.
- The triclinic forms are the most exposed: half lie within 6.75%, and about one in five within 1%.
- Check against the earlier C2 search (per-cell symmetry enumeration): 2,803 C2 entries within 7.4% here, 2,831 there.

## Not yet done

- Deduplication by crystal form.
- The spread of cells in a real serial series, to turn distance into a probability of splitting.
