# Worked example: the two groupoids and their cosets for photosystem II

Cell: PDB 2WSC, P 1 21 1, 120.7, 189.1, 129.4 Å, β = 91.2°. Script: `psii_groupoid_example.py`; full output: `psii_groupoid_example.txt`. Nothing here is a test of a claim; it illustrates the definitions in Methods.

## Steps and numbers

1. Niggli cell N: 120.70, 129.40, 189.10 Å, 90, 90, 91.20°. Type 2, so already Selling-reduced. The old b becomes the new c.
2. H, the symmetry attached to N: the monoclinic 2/m, four operators (identity, inversion, twofold along the new c, mirror).
3. Prices of the twofolds on N:
   - 0%: the twofold along c, in H.
   - 5.92%: the twofolds along a and along b, which are the pseudo-orthorhombic ones. Proposition A9 gives 2√2 artanh(sin 1.2°) = 5.92%, so the two agree.
   - 19.69%: the pseudo-tetragonal swap of a and b (120.7 against 129.4 Å).
   - 88.8% and up: everything else.
4. Band 7.4%. Three twofolds fall within it and generate the snapped group K, which is mmm, order 8.
   - The next loop costs 19.69%, above twice the band (14.8%). The prices therefore show a gap, and K is unique.
5. Snap: the metric averaged over K gives 120.70, 129.40, 189.10 Å, 90, 90, 90°. The metrics K leaves unchanged form a three-dimensional space (the diagonal metrics), so the three dot products between a, b and c are forced zeros.
6. Closure: the symmetry-aware Selling reduction takes moves only at the forced zeros, plus relabellings. It gives 768 nodes, each a labelled basis.
   - A brute-force search over every unimodular matrix with entries −1 to 1 finds the same 768 obtuse bases, all in the closure.
7. The two groupoids:
   - The full groupoid has every arrow between the 768 nodes, 589,824 arrows.
   - The symmetry groupoid has the same nodes but keeps only the arrows that, carried back to N, are elements of H. That leaves 3,072 arrows, four per node.
8. Cosets: 192 clusters of 4 nodes each, which is 768 / |H| as expected. Each cluster is one indexing.
9. Prices of the indexings from the reference, on the measured cell:
   - 0%: the identity.
   - 5.92%: the twofold along a, which takes β to 180° − β. This is the Figure 1 ambiguity: frames land on either side of the right angle.
   - 19.69% and 20.56%: swaps of a and b.
   - 88.8% and up: the other 188.
10. Within the band, two indexings remain: the identity and the pseudo-orthorhombic twofold. These are the cosets of H in K. The intensities decide between them.

## What it shows

- The snapped group K builds the nodes; H only colours the arrows.
- The alternative indexing inside the band is an arrow that is not in H.
- Le Page's 3° gate corresponds to 14.8%; this cell sits at 1.2°, or 5.92%, well inside it. Whether a given search finds this operator for every frame is for R5 to test, not this example.
