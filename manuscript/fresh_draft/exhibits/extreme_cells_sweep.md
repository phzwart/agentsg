# Extreme real cells at Le Page's 3 and 1 degrees

Exploratory, not the formal test of C4. Script: `fat_cells_sweep.py`; output: `fat_cells_sweep.txt`. The method is the same as `c4_band_sweep.md`, with one change: the search now has no range limit. Every lattice vector of admissible length is a candidate column, and a Rayleigh-quotient bound makes that complete. The procedure of C3 agrees with this exact enumeration in every case.

Operators within the band, for frames at distance p from the ideal (p from 0 to 8%):

| Cell | Symmetry | 3° (14.8%) | 1° (4.9%) |
| --- | --- | --- | --- |
| β′-CLC, oI 57.4 × 22.8 × 5.69 Å (primitive 31.0 × 5.69 × 31.0) | 8 | 8 (6–8 at 8%) | 8 up to 2% |
| β′-MPM, oI 76.2 × 22.6 × 5.67 Å (primitive 39.9 × 5.67 × 39.9) | 8 | 8 (8–12 at 8%) | 8 up to 2% |
| Same cell, if it were primitive | 8 | 24 | 8 |
| Silver behenate, aP 4.18 × 4.72 × 58.34 Å, 89.44, 89.63, 75.85° | 2 | 30 (14–24 at 8%) | 4 |
| β-Cu phthalocyanine, mP 19.41 × 4.79 × 14.63 Å, β 120.9° | 4 | 4 | 4 |
| Coronene, mP 16.11 × 4.70 × 10.10 Å, β 110.9° | 4 | 8 | 4 |
| Hexabenzocoronene, mC 45.38 × 5.18 × 18.27 Å, β 106.3° (primitive 25.0 × 5.18 × 22.8) | 4 | 4 | 4 |

Sources for the cells:
- β′ fats: van Langevelde et al. (2000), Acta Cryst. B56, 1103.
- Silver behenate: Blanton et al. (2011), Powder Diffr. 26, 313 (COD 1507774).
- β-Cu phthalocyanine: Brown (1968), J. Chem. Soc. A, 2488.
- Coronene: Fawcett & Trotter (COD 5000186).
- Hexabenzocoronene: Kübel et al. (2000), J. Mater. Chem. 10, 879 (COD 7203949).

## Reading

- **Needles.** Silver behenate, aspect ratio about 14, gives 30 operators at 3° against a symmetry of 2, which is 15 indexings for P-1. At 1° it gives 4: the identity, the inversion, and its pseudo-monoclinic twofold along the long axis (α and β lie within 0.6° of 90°).
  - Adding one short vector to the long axis is a shear of about 4.18 / 58.3, or roughly 4°. That is of the same size as Le Page's window, so these shears count as near-symmetries at 3°, and several of them compose.
  - The list grows smoothly as the short-to-long ratio drops towards the tolerance. It is a continuum, not a failure.
- **The fats are tamed by centring.** The body-centred primitive cell is far less thin than the conventional one. The same edges in a primitive lattice would give 24 operators at 3°.
- **Plates stay at their symmetry.** Their short axis is the stacking axis, and adding a long vector to it changes the cell a lot, so no cheap shear exists.
  - Coronene is the one exception, with 8 operators at 3°. That is a single pseudo-symmetry, and it is gone at 1°.
- For C4: at 3° the list stays at the lattice symmetry except for cells with one axis much longer than the other two. There it grows with the aspect ratio. At 1° every real cell here is back to its symmetry or one pseudo-symmetry.
- The made-up needle in `c4_band_sweep.md` used a search limited to entries −1 to 1, so its counts at large p are lower bounds. This run has no such limit.
