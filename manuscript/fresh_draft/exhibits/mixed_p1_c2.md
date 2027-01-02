# A P1 frame against an assigned C2 target

Script: `mixed_p1_c2.py`; output: `mixed_p1_c2.csv`. Thirteen deposited C2 forms (2C90, 2IVU, 1GHX and ten drawn from the Figure 1 candidates), 200 frames each at strains of 0.5%, 1%, 2%, 3% and 5% (13,000 frames).

## Two routes

- Comparing Niggli cells directly, with the target's lattice group as the only freedom, is right only when the true map between the two Niggli cells lies in that group.
- Transferring the symmetry means finding the frame's twofold from its metric (Le Page at 3°), imposing it, and building the frame's own C 1 2 1 cell by the rule; the route is right when the map to the target's C 1 2 1 cell lies in 2/m.

## Result

- Transfer: right in every frame where one twofold with a centred lattice was found, at every strain up to 3% (all 13 forms). At 5%, one frame of 8IFO was wrong; the rest of the 5% frames were either right or had no single twofold.
- The Le Page gate found no twofold in no frame up to 2%, in 1 to 4 frames of 200 at 3%, and in 36 to 61 of 200 at 5%. At 5% some frames gave more than one twofold (4QBG 39, 8IFO 18, 9R9J 2) or a twofold with a primitive lattice (4QBG 8).
- Direct comparison of Niggli cells: 2IVU is wrong in 78 to 102 of 200 frames at every strain, since it sits on the boundary. Forms farther from it fail as the strain grows: 1GHX is right in 200, 184, 149, 146 and 113 of 200 across the five strains, and 1QJ6 in 195, 156, 130, 135 and 113.

## Reading

Once the frame's lattice symmetry is found from its metric, reindexing onto an assigned target is a coset of 2/m. The point group of the frame need not be known; its lattice symmetry is enough. The groupoid is needed where the basis comes from reduction alone: a frame kept in its reduced cell, a triclinic lattice, or a frame whose twofold falls outside the tolerance.
