# C4 sweep: how long is the list at Le Page's 3 and 1 degrees?

Exploratory only. The formal test of C4 needs real crystals that the sandbox has not used. Script: `c4_band_sweep.py`; output: `c4_band_sweep.txt`.

## How it is done

- There are fourteen ideal lattices: one of each Bravais type, plus the photosystem II cell, a needle (20, 25, 300 Å), a plate (150, 160, 20 Å) and a triclinic control. Each starts from its primitive Selling-reduced cell.
- Two frames, A and B, are drawn for each lattice. Each is an independent random perturbation of the ideal metric, at an exact affine-invariant distance p of 0, 0.5, 1, 2, 4 or 8%, with five seeds per p.
- There are two bands:
  - Le Page's 3°, which is 14.8% through the twofold conversion (A9).
  - Le Page's 1°, which is 4.9%.
- Truth: every unimodular matrix with entries −1 to 1 that takes A to within the band of B.
- Procedure (C3): the loops of A priced within the band plus p0, times one operator P0 within the band, filtered at the band. This is compared with the truth.

## Results

- At 3°, the list is the lattice symmetry and nothing more for every type, up to p = 4%. That means 48 operators for cubic, 24 hexagonal, 16 tetragonal, 12 rhombohedral, 8 orthorhombic, 4 monoclinic and 2 triclinic. For a crystal with only inversion the number of indexings is half of these; for a crystal with point group of order g it is about operators / g.
- The photosystem II cell gives 8 at 3°: the pseudo-orthorhombic group. At 1° it gives 4, so the ambiguity drops out.
- The needle is the exception. At 3° it gives 40 to 54 operators, where its symmetry has 8. At 1° it gives 8. This fits the sandbox's scope note that extremely thin cells at large tolerances are refused, and the relative measure is what makes it visible: long axes tolerate shears that look small in angle.
- The plate stays at 8, rising to 14 at p = 4 to 8%.
- At 1° with p of 4% or more, A and B are often further apart than the band, so the list is empty in 71 of 364 cases. The band is then tighter than the spread between the frames.
- The procedure agrees with brute force in 293 of 293 cases at 1° and in 362 of 364 at 3°.
  - The two disagreements are both the needle at p = 8%, and both are artefacts of the search range: the needed operators and loops have entries of ±2.
  - Rerun with entries −2 to 2, both agree exactly (42 and 40 operators).
  - The needle counts in the table at large p are therefore lower bounds.

## What it shows

- For equant cells, even Le Page's generous 3° keeps the list at the lattice symmetry, with a handful of indexings.
- Pseudo-symmetry shows up as exactly the expected extra group (photosystem II).
- Needles at large bands are the case where the list grows, and where the band has to be set with care.
