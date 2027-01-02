# First synthetic case for the Le Page result: a monoclinic face

Script: `c5_face_case.py`; output: `c5_face_case.txt`. Exploratory.

## Setup

- The face cell is mP, 30, 40, 50 Å, with β = 126.87°. That angle puts the Selling parameter a·d at exactly zero, a zero that 2/m does not force.
- Two frames are pushed off the face in opposite directions, by the same price t, with small noise in the directions 2/m leaves free. Each frame is Selling-reduced on its own.

## What came out

- The two frames reduce to different cells at every offset, so the operator between them is an arrow between two nodes, not a loop. Brute force finds 16 operators within 3°, and C3 agrees in every case.
- A naive Le Page model, which applies the group of A's twofolds to A's reduced cell, finds none of them. The cheapest true operator, priced between 0.3 and 10%, is never in that group.
- **But this is not a fair miss.**
  - On the face, c + a is perpendicular to a and has length 40 Å, equal to b. The face lattice is therefore tetragonal (40, 40, 30 Å), and the frames are pseudo-tetragonal.
  - A real Le Page pipeline would find those near-twofolds in each frame and take both to the same conventional cell, so it would not miss.
  - The naive model fails only because it skips that step.

## What it teaches

- In mP, every zero beyond the two forced ones (a·c, a·d or c·d) puts two lattice vectors of the a–c plane at right angles. It therefore raises the lattice to orthorhombic or higher.
- So a monoclinic primitive cell has no unforced face that is not also a near-symmetry, and Le Page's twofolds see every ambiguity near mP.
- The cases where the closure beats Le Page must come from faces that raise no symmetry:
  - triclinic sorts with an accidental zero, which is the Niggli instability of Andrews et al. (1980);
  - possibly the centred monoclinic sorts.
  This needs checking sort by sort on the Delone graph.
- The Le Page baseline has to be re-implemented from the paper, including the conventional-cell step (Le Page 1982; Sauter et al. 2004), before any miss counts.
