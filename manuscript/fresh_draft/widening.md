# Widening the closure: measured cells

Methods, definitions. Follows the exact-cell section (groupoid.md). Definitions and flow of thought, not prose. Drafted 2027-01-01 from the earlier draft (manuscript/selling_reduction, Section 3.4 and Appendix A), for the author to check.

## 1. Why widening is needed

- A measured cell is rarely exactly on a right angle. A right angle measured as, say, 90.25 degrees gives a conorm that is small, of either sign.
- Selling reduction then rejects the neighbouring cells that the exact lattice has: their conorm comes out slightly negative.
- So the exact closure of the measured metric has fewer reduced cells than the lattice the crystal belongs to. In the monoclinic example, one cell instead of six.
- Two measurements of one crystal that fall on opposite sides of the right angle reduce to different cells, and the exact closure of either one does not contain the other.

## 2. Two measures of mismatch

- The picture (author, 2027-01-01): a ball in real space, carried through the change of cell, becomes an ellipsoid. Its squared axes are the eigenvalues of one metric whitened by the other. Both measures below are read off that ellipsoid.

- Strain: how far a metric must move, measured relative to the metric itself, so that it is the same in every basis and for every common scale of the cell.
  - A strain of eta changes the dot product of any two lattice vectors by at most eta times their lengths (Proposition A4 of the earlier draft).
  - It equals twice the Green-Lagrange strain between the two cells (cite Schlenker et al., 1978).
- Geodesic distance: the affine-invariant distance between two metric tensors (cite Moakher, 2005; Pennec et al., 2006; Bhatia, 2007).
  - It agrees with the strain to first order, is a true distance, and every change of basis leaves it unchanged.
  - It equals twice the logarithmic (Hencky) strain (cite Neff et al., 2016).
- The strain decides which cells are admitted; the geodesic distance prices operators.

## 3. The price and the band

- The price of an operator P from a reference metric to a new metric: the geodesic distance between the new metric and the one P predicts from the reference, after the best common scale.
- Price zero: an exact symmetry or reindexing of one lattice.
- The band: the largest price accepted, fixed before the data are seen.
- A band epsilon is covered by widening the reference at the strain

$$\eta = e^{\epsilon} - 1$$

- Only proper operators are returned: P and minus P predict the same metric.

## 4. The widened closure

- Definition: every superbase that is obtuse for some metric within strain eta of the measured one.
- In words: the reduced cells of every exact lattice that the measurement could have come from at that tolerance.
- Each superbase has a depth, the strain to the nearest metric that makes it obtuse. It belongs to the widened closure when its depth is at most eta.
- The definition names no starting cell, order of steps or basis, so the set is the same whoever computes it.
- Each exact lattice within the band brings its own closure (groupoid.md). The widened closure gathers their reduced cells, and the measured cell borrows their structure.

## 5. It is finite, and it is listed exactly

- The partial sums of an obtuse superbase are shortest in their parity classes. Within strain eta, every vector of an admitted superbase lies in a ball around the shortest vector of its class (Lemma A6).
- So the candidates are finitely many and are listed without assuming a window of coordinates.
- Finite does not mean small: for needles and plates at large bands the balls hold many vectors, and the implementation refuses above a stated size.
- Walking from the reduced cell, taking a Selling step wherever a conorm is within the band of zero, is not enough. A member can be reachable only through a non-member. The listing uses the balls.

## 6. Widening the reference alone is enough

- If an operator from a reference to a new cell has price at most epsilon, the new cell's reduced cell, carried back by that operator, lies in the reference's widened closure at eta (Lemma A7).
- So the reference is widened once, and each new cell is reduced once. This is the workflow shortcut; the claim is the completeness it gives.
- Candidates: each member of the reference's widened closure, in each labelling, paired with the new cell's reduced cell.
- Keep those within the band. The true operator is among them whenever its own price is within the band.

## 7. What the widened closure is not

- It has no group of symmetries of its own. Two near-symmetries compose to one whose price is at most the sum, which can fall outside the band.
- So the widened set is not itself a groupoid. The guarantee rests on the finite listing (Sections 5 and 6); the exact closures of the nearby lattices explain what is listed.
- The near-symmetries are bounded on both sides by the symmetries of the nearest symmetric lattice (Proposition A10).

## 8. Pseudo-symmetry in these terms

- A symmetry of a nearby lattice of higher symmetry enters the list when its price is within the band. That is a pseudo-symmetry, with a price.
- For a twofold the price is exactly twice the geodesic distance to the metrics it would leave invariant, which converts Le Page's obliquity exactly: about 5% per degree, 14.8% at 3 degrees (Proposition A9).
- For threefold, fourfold and sixfold axes there is no exact conversion.
- Candidates that differ by an element of the Laue group index the crystal the same way. The distinct indexings are the classes; the price orders them, and the intensities decide among them.

## 9. Worked example (from the earlier draft)

- The monoclinic cell with the edges of the exact example, beta set to 92 degrees so that it lies near an orthorhombic lattice, then given a metric error of strain 0.82%.
- Its widened closure grows with the strain: one member at 0.1%, two at 0.3%, three at 0.6%, the six of the monoclinic ring from 1%, and sixteen at 7.4%.
- The six of the ring enter below 0.8%; the other ten members of the nearby orthorhombic lattice enter between 3.8 and 5.1%.

## 10. What this section feeds

- R2: the list within the band is finite and complete.
- R3: the price list, near pseudo-symmetry and right angles.
- R4: the band, set from the spread between crystals of one form.


## 11. The factor of two

- Notation as in the outline: A the reference, B the other cell, d the price, delta the band.

$$C_\delta = \{P : d(A \cdot P, B) \le \delta\}$$

$$H_\varepsilon = \{h : d(A \cdot h, A) \le \varepsilon\}$$

- Pick one P0 in the list, with price p0. The price is unchanged when one operator is applied to both metrics, so for Q in the list, d(A·QP0⁻¹, A) = d(A·Q, A·P0) ≤ delta + p0. The reverse step is the same triangle inequality.

$$H_{\delta - p_0} P_0 \subseteq C_\delta \subseteq H_{\delta + p_0} P_0$$

$$\delta + p_0 \le 2\delta$$

- Tight: B symmetric under a twofold g, A at distance delta from B. The identity and g each cost delta; the loop g on A costs 2 delta (Section 8).
- Counted once: 2 delta is a loop price. In distance to the symmetric lattice it is delta.
- A gap in the loop prices (none between epsilon and 2 epsilon) makes the loops within epsilon a group; its lattice is the snap, and the list is an exact coset of that group. Without a gap the list is complete and priced, with no coset label.
- Source: Propositions A9 and A10 of the earlier draft, restated here.
