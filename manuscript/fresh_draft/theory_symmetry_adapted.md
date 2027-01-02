# Why a blind face vanishes in the conventional cell

Theory note, 2027-01-01, written to explain the five matched pairs (`exhibits/c2_cross_face_match.md`) and tested on 447 cross-face pairs from the PDB (`exhibits/c2_conventional_test.txt`).

## The observation

- Two deposits of one C2 form lie on opposite sides of a blind face. Their Selling-reduced primitive cells differ by a flip priced at 1–3%.
- Written in the conventional C 1 2 1 cells, the same two crystals need no reindexing. The flip becomes the identity, or an element of 2/m.
- This holds for all 447 cross-face pairs tested.

## Two ways of choosing a basis

Reduction chooses a basis from the metric alone. Write the reduced basis of a lattice with metric G as a piecewise-constant map of G:

$$B_{\mathrm{red}}(G) = B_{\mathrm{conv}}(G)\, P(G)$$

Here the conventional basis is chosen from the crystal's point group H first, and from the metric only for the freedom that H leaves. P(G) is a rational matrix that jumps wherever the reduction jumps.

The symmetry-adapted choice lives on the stratum of metrics that H fixes. On that stratum, H fixes some directions outright: the twofold axis for monoclinic, all three axes for orthorhombic. The conventional cell is then a lower-dimensional reduction over what remains: the net perpendicular to the twofold for monoclinic, nothing for orthorhombic and higher, everything for triclinic.

## The statement

Across a face, let the reduced bases on the two sides be related by the flip g. Carried to the conventional bases, the flip is

$$T = P_A\, g\, P_B^{-1}$$

- If the conventional basis does not jump across the face, both reduced bases come from the same conventional basis. Then g is the change of labelling between them, and T lies in H.
- If the conventional basis does jump, T lies in the normalizer of H in GL(3, Z) and outside H. That is a genuine change of conventional setting.

So a face of the full reduction domain splits into two kinds once H is known:

1. **Gauge faces**: the face meets the stratum of H away from the boundaries of the restricted reduction. The flip is a relabelling of the primitive cell and vanishes in the conventional cell.
2. **Surviving faces**: the face coincides, on that stratum, with a boundary of the restricted reduction. The flip is a real reindexing even after H is assigned.

In groupoid terms, choosing the conventional cell defines a map from the groupoid of reduced cells to the groupoid of symmetry-adapted cells. Gauge arrows go to H, so they drop out of the cosets. The alternative indexings that remain once H is known are the cosets of H in the image.

## Where each blind face falls

Blind faces occur only in the aP, mC and oI Delone sorts.

- **oI:** the three twofold axes fix the conventional I cell outright, so every oI blind face should be a gauge face. This is consistent with agentsg's coset baseline catching all four oI blind cases.
- **mC:** the twofold fixes b. A blind face is a gauge face unless it coincides with a boundary of the reduction of the net perpendicular to b, which is where the monoclinic cell choice (C, A or I setting) flips. The a = b face of the C-centred cell is of the gauge kind. All 447 PDB pairs tested confirm this.
- **aP:** H = {±I} fixes no direction, so the conventional cell is the reduced cell itself. Every blind face survives, and so do the three double-blind corners.

## What this means for the paper

- Blind faces bite in two situations:
  - before the point group is assigned, which is the state of indexing at the start of serial processing, for every crystal system;
  - after it is assigned, for triclinic crystals, and for monoclinic faces that coincide with a cell-choice boundary.
- The groupoid of reduced cells is the right object before H is known. After H is known, the right object is its image in the groupoid of symmetry-adapted cells, and the closure built on the snapped metric, with ties decided by H, already works there.
- The real C2 crystals in Figure 1 illustrate the first situation only.
- The position in one statement:
  - **Before the point group is assigned,** reindexing is a groupoid problem in every crystal system. This is the state at the start of serial processing.
  - **After assignment, where the point group anchors the axes,** every remaining ambiguity is a coset in a group written in one conventional cell: merohedral (cosets of the point group in the lattice's group) and pseudo-merohedral (cosets in the snapped group of the nearby higher symmetry). That is group theory with a tolerance.
  - **The exception** is P1, where nothing anchors the axes and the blind walls remain. All six mC blind faces tested as gauge faces under the International Tables C 1 2 1 rule (numerical evidence, and a proof in theory_mc_it_rule.md for the standard setting C 1 2 1, cell choice 1, the rule the paper adopts; to be checked).
- The guarantees still matter after assignment: the group must be the snapped group, complete within twice the tolerance (C3), and the priced list (C2, C4) says how many alternatives to test.

## Still open

1. Numerical evidence only (exhibits/mc_conventional_test.md): under the International Tables C 1 2 1 rule, all six mC blind faces are gauge faces, on their worked examples and on 1,535 sampled points, with no tie in the rule. A proof that the rule's boundaries are all raising walls is now written in theory_mc_it_rule.md, with an exact check of its part A; it awaits the author's check and a reading of the rule against the text of Vol. A.
2. Prove that oI blind faces are all gauge faces.
3. Run the same PDB test on P1 entries, where the theory predicts that every cross-face pair needs a real reindexing.
