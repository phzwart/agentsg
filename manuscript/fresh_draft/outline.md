# Reindexing operators are the cosets of a crystal's symmetry within the groupoid of its lattice's reduced cells

Title agreed by the author, 2027-01-01 (replaces the working title "The Selling closure"; "closure" at most a descriptive word in Methods).

Phase: claims
Gate passed: 2027-01-01
Round: 0
Official model or analysis version: to be named before the first formal test (the draft cites agentsg 0.5.0)

## Main claim
Reindexing operators are cosets of the crystal's groupoid in its lattice's groupoid.
(Agreed by the author, 2027-01-01, replacing the earlier claim below.)

- Meaning: the objects are the reduced cells of one lattice. The lattice's groupoid has every operator between them as arrows; the crystal's groupoid is the subgroupoid that keeps the crystal's own symmetry (its point group at each cell). The alternative indexings are the cosets of the small groupoid in the large one. The coset picture inside one cell (Flack 1987, twin laws by coset decomposition; applied to serial data by Gildea & Winter 2018) is the one-object case.
- For measured cells: the cosets are carried over through the snapped lattice and kept within the band. The band plays the role of Le Page's delta, and the price converts it (for a twofold, about 5% per degree; Le Page's 3 degrees is about 14.8%). The result is a finite list, each entry with its price, guaranteed complete within the band. This guarantee is now a consequence of the claim, not its headline.
- Would sink the paper: (i) an operator between reduced cells of an exact lattice that is not a member of a coset of the crystal's groupoid in the lattice's groupoid; (ii) for measured cells, one pair whose true operator lies within the band but is missing from the list.
- Earlier main claim (superseded 2027-01-01): "For two measured cells of the same lattice, every reindexing operator within a stated tolerance can be listed, each with its price, and the list is guaranteed complete."
- Open: S10 now states the coset result (done 2027-01-01). S1 to S9 and the claim-to-result map were written for the earlier claim; to be checked against the new one.
- Data set aside (neither set exists yet, so the sandbox has not touched them):
  - Simulated cell pairs with the true operator built in, for S1, S2, S3 and S5. Generated after the claims are fixed, run once, weighted towards needles, plates and cells near higher symmetry, checked by an independent brute-force search.
  - Real crystals the sandbox has not used, for S4. Source to be chosen.
- Carried over from the sandbox:
  - Decisions
    - The groupoid is the route to the claim: one short passage in theory, absent from the title, abstract and claim. Superseded (author, 2027-01-01): the groupoid is now a subclaim (S10); whether it enters the title or abstract is open.
    - The 1,560 constructed cases in the draft belong to development and do not count as the formal test.
    - The PDB numbers already in the draft are illustration only.
    - Scope: primitive cells related by a unimodular operator; strain below 25%; extremely thin cells at large tolerances are refused.
  - Ruled out
    - The fixed set of 6,096 matrices alone for measured cells at any tolerance: it misses the true operator for a thin plate.
    - Walking from the reduced cell through near-zero conorms: a member can be reachable only through a non-member.
    - Separate tolerances per conorm (construction B): refuted by a needle counterexample.
  - Kept in this paper (author, 2027-01-01)
    - Pseudo-symmetry and cells near right angles are the core cases: they are where existing methods fail.
  - Moved to the applications paper
    - Archive search and the sorted key, symmetry assignment, comparison of lattices.

## Paper structure (locked by the author, 2027-01-01, final)

Premise: reindexing is a groupoid-coset problem, not a group-coset problem. Baselines are context, not opponents: each comparison shows which of the proven guarantees a method already has. Cost is a remark, not a headline. NCDist is related work (a distance for database search), not a reindexing baseline.

1. **Introduction**, four steps:
   - Serial sets of lattices need reindexing.
   - Photosystem II shows where the geometry makes it hard.
   - Group-coset tools (Flack 1987; POINTLESS; cosym) stop at one reduced cell.
   - The groupoid closes that gap with a guarantee.
2. **Background**, no claims:
   - The price between two cells: the affine-invariant distance (Pennec et al.; Moakher).
   - Group cosets and twin laws (Flack 1987).
   - Groupoids and their cosets (Higgins 1971; Brown).
   - Selling and Niggli reduction.
3. **Methods**:
   - The tie rule: ties count only where H forces them, with a rounding epsilon only (Grosse-Kunstleve, Sauter & Adams 2004).
   - Building the widened closure.
   - The procedure: snap at 2δ, build the closure, sort by H, filter at δ.
   - The Delone-sort graph and the face-offset generator.
   - Baselines reimplemented from their papers (Le Page; the cosym coset method; the bounded unimodular search of Kabsch 1993 and cctbx).
   - Real crystals (fats, silver behenate, plates, pseudo-symmetric middle cases).
   - The PDB census.
4. **Results**, one section per claim:
   - C1: reindexing operators are cosets in the groupoid; free-action lemma (count = closure size / |H|).
   - C2: a finite list, guaranteed complete.
   - C3: the factor of two.
   - C4: the list stays short: the face bound per Delone edge, with the fats, silver behenate and plates as extremes.
   - C5: the blind-face map, 17 of 45 edges, with the three triclinic double-blind corners.
   - C6: the census.
5. **Discussion**, short:
   - What the guarantee buys.
   - The cost of checking against a bounded search.
   - The open snap bound, which touches only the labels.
6. **Appendix**:
   - The proofs.
   - The fixed list of 6,096 matrices as a shortcut.
   - A worked example for every edge and corner of the Delone graph.
7. **Supporting information**: code, scripts and file names, referenced by section.

The older sections below (Subclaims S1 to S9, R1 to R6 and the section drafts) are superseded where they conflict with this structure and are folded into it in the next round.

## Claims, sorted (2027-01-01, worked through at the author's request; agreed by the author the same day)
Notation: A is the reference cell, B the other cell, delta the band. The price d is the symmetric distance between metrics after the best scale, and it is unchanged when one operator is applied to both metrics. An operator P is within the band when d(A·P, B) ≤ delta. A loop of A is an operator h with small d(A·h, A); its price is that distance.

C1. Structure, exact lattices (S10). Reindexing operators are cosets of the crystal's groupoid in the lattice's groupoid. The arrows from A to B are one arrow times the lattice symmetry at A (Flack 1987); the alternative indexings are the cosets of the crystal's point group in that set. They include the classic ones inside the lattice symmetry and the arrows between different reduced cells. The enumeration is a multiplication table and goes to Methods; the 6,096 set is its lookup table (old S1).
   - Proof route (author, 2027-01-01): citations plus one lemma. Completeness of the closure: Kurlin, plus every tie the symmetry forces. Connected: any two bases of one lattice are related by an integer matrix. Cosets of a wide subgroupoid: Higgins (1971), Brown. New lemma: two arrows give the same indexing exactly when they differ by an element of H. H acts freely on labelled bases, so the number of indexings is the closure size over the order of H (photosystem II: 768 / 4 = 192).
   - The closure is larger than the symmetry group: it splits into orbits of exactly the group's size, one per reduced shape, so it is larger whenever some Selling move or relabelling is not a symmetry (photosystem II: 768 nodes against an orthorhombic group of 8).
   - Exhaustive check (author): walk the transformation graph of the 24 Delone sorts, with each compatible H, on each sort's symbolic metric (no numbers, so no accidental ties), and check the coset count for every pair. Finite, so a proof; a candidate for the Lean development.
   - The argument in one line (author): Le Page at twice the band gives the group, the closure gives every indexing solution, and the cosets of H in the closure are the reindexing operators. Le Page alone gives symmetries within one cell, never the arrows to the other reduced cells.

C2. Guarantee, measured cells (old S2, S3). Wording agreed (author, 2027-01-01; no coined terms): "For a reference cell and a tolerance on the affine-invariant distance between metric tensors, every reindexing operator to a cell within that tolerance lies in a finite list computed from the reference alone." (Lemmas A6, A7.)
   - "Price" is that distance; the ball is how the proof runs, not a term of the claim.

C3. The factor of two (author, 2027-01-01: stated outright as the claim). "Snapping at twice the tolerance, then filtering at the tolerance, is sufficient, and the factor of two cannot be dropped."
   - Sufficient: the two-line triangle-inequality proof below (A10). Cannot be dropped: the tight case below, shown on two photosystem II cells (exhibits/psii_groupoid_example.md), where a snap at the tolerance misses one whole indexing.
   - The snapped symmetry can lie more than twice the tolerance from the reference (author, 2027-01-01): several cheap twofolds combine, and the one metric carrying all of them can sit further out than any single twofold's metric (the open bound for several twofolds). This does not cost completeness. A larger group only adds candidates, and the filter at the tolerance, against the measured reference, removes the extras. What is at risk is the coset label, never an operator.
   - What completeness does need: the group must contain every loop of the reference priced within twice the tolerance (the triangle inequality puts every operator on the list inside those loops times one operator). The twofolds generate the lattice symmetry (Le Page's premise, cited to Le Page 1982), so in practice they are enough. To guarantee it without a new theorem, generate the group from every loop priced within twice the tolerance, not only the twofolds; those loops form a finite list (the widened closure of the reference at twice the tolerance, Lemmas A6, A7). A larger group is harmless, for the reason above.
   Earlier heading, kept: Structure, measured cells (replaces the "snap at twice the band" step; old S6 becomes its exhibit). Take any one operator P0 within the band, with price p0. Then every operator within the band is a loop of A priced within delta + p0, times P0; and every loop priced within delta − p0, times P0, is within the band. Since p0 ≤ delta, one coset of A's loops priced within 2 delta holds the whole list.
   - Proof in two lines, by the triangle inequality (Proposition A10 of the earlier draft); Methods, widening.md Section 11.
   - The factor of two is needed: B exactly symmetric under a twofold g, A at distance delta from B. Then the identity and g both cost delta, and the loop g on A costs exactly 2 delta (Proposition A9). A band of delta on the loops misses one of the two indexings.
   - The factor is counted once, in prices. In distance to the symmetric lattice it is delta: a twofold priced 2 delta has its symmetric lattice at distance delta (A9). The earlier route, a lattice within delta of B lies within 2 delta of A, is true but counts in distances, so it reaches loops priced 4 delta: looser than needed.
   - When the loop prices show a gap, no loop priced between epsilon and 2 epsilon, the loops priced within epsilon form a group (A10). Its lattice, A averaged over the group, is the snap, and it is unique. The list is then an exact coset of that group: the coset picture of C1, carried over with prices. This settles uniqueness: the guarantee never uses the snap, and the snap is named only where a gap makes it unique. Without a gap the list stays complete and priced, and no coset label is given.
   - The open bound for a snap with several twofolds therefore touches only the labelling, never the guarantee. It stays PROVISIONAL.
   - Le Page's delta converts to the band through the twofold price: about 5% per degree, 14.8% at 3 degrees (A9; exact for twofolds only).
   - Would sink it: an operator within the band outside the coset of loops priced within delta + p0; or a gap case where the list differs from the coset of the snapped group.

C4. A realistic band keeps the list short (old S4).
   - Band (author, 2027-01-01): Le Page's usual maximum of 3 degrees, converted through the twofold price to about 14.8%. If the list is short at that band, it is short at any tighter one.
   - Test: run the procedure at that band (snap at twice it, about 29.6%, filter at 14.8%) and count the distinct indexings per cell.
   - Still to fix before the test: the cell set (real crystals the sandbox has not used), and the count that counts as "few".
   - Note: the 3 to 14.8% conversion is exact only for twofolds (A9).
   - Proof plan (author, 2027-01-01, locked in): build the onset on the Delone-sort graph. Each edge is one Selling parameter going to zero, a step into a neighbouring sort, with the reindexing that goes with it. The list grows beyond the symmetry exactly when a non-symmetry operator's price drops under the band, which happens when the cell lies within the band of a face of its sort. So the derivation is one first-order bound per edge type on the price from a cell to that face. The price is the geodesic (affine-invariant Riemannian) distance, which is cited, not new. Faces are flat in G6 while geodesics curve, so a first-order bound is used (author: first order is fine).
     - Back-of-envelope version, to be replaced by the derivation: a shear that adds a short vector to the long one costs about the short-over-long ratio, roughly the inverse square root of the condition number of the metric. Onset therefore comes when the band times the square root of the condition number passes about one. Silver behenate is about 14 × 0.148, roughly 2; the primitive fat cells are near 1.
     - Tests of the bound: the needles (fats, silver behenate) and the plates below, at 3 and 1 degrees.
   - Worked extremes (author, 2027-01-01), each shown at 3 and 1 degrees (exhibits/extreme_cells_sweep.md):
     - Needles, fats: beta'-CLC and beta'-MPM (van Langevelde et al. 2000). Body-centring keeps them at their symmetry; the same edges in a primitive lattice would not.
     - Needle, silver behenate (Blanton et al. 2011): 30 operators at 3 degrees against a symmetry of 2; 4 at 1 degree (pseudo-monoclinic about the long axis).
     - Plates: beta-Cu phthalocyanine (Brown 1968), coronene (Fawcett & Trotter), hexabenzocoronene (Kuebel et al. 2000). They stay at their symmetry; coronene adds one pseudo-symmetry at 3 degrees.
     - Pseudo-symmetric cases in the middle (author: to find). Photosystem II (beta near 90) is in hand. Candidates from the twinning literature, cells still to be taken from the deposited entries: monoclinic fungal fatty acid synthase derived from an orthorhombic form (Jenni & Ban 2009; pseudo-orthorhombic); SIVmac239 Nef core in P212121 with a close to b (pseudo-tetragonal); Parkin's (2021) three monoclinic small-molecule twins that mimic orthorhombic, hexagonal and tetragonal metrics.

C5. Heuristics in use miss the arrows between reduced cells, near boundaries (old S7); checking them against the list.

C6. The archive: such forms are common enough to matter, and for them failure is close to certain (old S8, S9, census).

Supporting, not a headline: old S5, the fixed-list shortcut up to a limit computed per cell. Goes to the appendix (author, 2027-01-01).

Author's earlier step 4, kept for the record: "the higher symmetry to snap to is the one within twice the band". C3 keeps his factor of two, placed on the loop prices, and moves the snap to where a gap makes it unique.

## Subclaims (earlier numbering; mapped to C1 to C6 above, to be folded in the next round)
### S10 (top subclaim, author 2027-01-01): For an exact lattice, the operators between two of its reduced cells that respect the crystal's symmetry form one coset of the crystal's groupoid in the lattice's groupoid, and the alternative indexings are these cosets.
- Statement: the objects are the reduced cells of one lattice. The lattice's groupoid has every operator between them as arrows; the crystal's groupoid is the wide subgroupoid whose loops at each cell are the crystal's point group (cosets of a wide subgroupoid: Higgins 1971; Brown). The arrows from cell A to cell B are one arrow times the lattice point group at A; the alternative indexings from A to B are the cosets of the crystal's point group in that set. The coset picture inside one cell (Flack 1987, twin laws by coset decomposition; applied to serial data by Gildea & Winter 2018) is the one-object case. Arrows between different reduced cells lie in neither cell's point group, and a Le Page-style search never produces them; the groupoid expands the coset picture (author's word: an expansion, not a complement).
- Test: the proof; on exact simulated lattices, every operator between reduced cells, found by brute force, falls in exactly one coset, and the count of cosets matches the index of the crystal's point group in the lattice's.
- Would sink it: an operator between reduced cells of an exact lattice that is in no coset, or two cosets that overlap. Weaker form: every exact lattice has a single reduced cell up to relabelling, so the expansion adds nothing; the monoclinic ring example (groupoid.md) already argues against this.
- Data used: new, simulated (exact cells)
- Status: open
- Prior art to read in full first: Flack (1987), Acta Cryst. A43, 564, doi:10.1107/S0108767387099008, the original coset decomposition (cite for the idea); Gildea & Winter (2018), for the serial-data use only; the cosym implementation it describes; Higgins (1971) and Brown for the coset definition.

### S8 (PROPOSED): In real sets of lattices, cells whose indexing the geometry leaves open are common.
- Test: on crystals the sandbox has not used, the share of same-form pairs with more than one indexing within the tolerance, and the share of cells near a right angle or a higher symmetry.
- Would sink it: such cells are rare. The share that counts as "rare" is to be set before the test.
- Data used: new (proposed: PDB entries released after the snapshot; the same set can serve S4)
- Status: open
- From the sandbox (exploratory, already seen): about one same-form PDB pair in thirteen left a priced alternative open at 7.4%; 21% of PDB entries had a higher lattice within Le Page's 3 degrees; mP cells near hP were almost always undecidable from the cell. These say what the cell cannot decide, not how often data were misindexed.

### S9 (PROPOSED): The failure rate of current reindexing is low on average and close to certain for a crystal form that sits near a reduction boundary.
- Statement (author, 2027-01-01): the marginal failure rate of Le Page-based reindexing is a percent or two. For a form whose cell sits near a boundary of the reduction cone, such as the monoclinic photosystem II case with beta close to 90 degrees, the serial frames of that one form land on either side of the boundary (through packing differences or other causes), and reindexing fails systematically unless the ambiguity is handled explicitly. The claim is about the rate conditional on such a form.
- Case: Aaron Brewster's real serial data on photosystem II illustrates it (Figure 1). This is one crystal form, not a perturbative series.
- Test (author, 2027-01-01): no separate fresh test. A census over the PDB crystal-form clusters (1,858 clusters with member cells, operators to the reference, indexing classes and their prices, on the crystal-form-records branch), counting how often the situation occurs. The criteria are fixed from theory before counting, and every cluster is counted.
  - At risk (author's criterion): the widened Selling closure of the reference cell has more members than its exact closure, so a measured cell of that form can reduce to a different cell.
  - Realized (PROPOSED): at least one member of the cluster reduces to a different member of the closure than the reference does, so the form is actually split across the boundary.
  - Band for widening (PROPOSED): the cluster's own spread, the largest price from a member to the reference; the 7.4% default reported alongside.
  - Report: the share of clusters at risk and realized, and the Le Page-based search's failure rate within each group against its rate over all clusters.
- Would sink it: forms at risk are rare, or the Le Page-based search fails in them at close to its overall rate.
- Data used: already seen (the clusters were built in the sandbox). Reported as a census of the whole archive under criteria fixed beforehand.
- Status: open
- From the sandbox (exploratory): the pipeline's misses concentrated by case family, 1 of 780 on the general benchmark against 10 of 120 in the stress cases.

### S1: For an exact lattice, every operator between two reduced cells lies in one fixed set of 6,096 matrices.
- Test: the proof, and the simulated pairs without error.
- Would sink it: an operator between two reduced cells of one lattice that is outside the set.
- Data used: new, simulated
- Status: open (the draft reports a proof checked in Lean; not rerun here)

### S2: For a measured cell, the reduced cells within the tolerance are finite in number and can all be listed.
- Test: the proof, and the list against brute force.
- Would sink it: a reduced cell within the tolerance that is missing from the list.
- Data used: new, simulated
- Status: open (the draft reports a proof by hand)

### S3: Widening the reference alone is enough to find every operator within the tolerance.
- Test: the proof, and recovery of the built-in operator.
- Would sink it: a true operator within the tolerance that is missing from the candidates.
- Data used: new, simulated
- Status: open (the draft reports a proof by hand)

### S4: At a tolerance fixed beforehand from the spread between crystals of one form, few distinct indexings remain.
- Test: number of distinct indexings at that tolerance, on crystals the sandbox has not used.
- Would sink it: many distinct indexings left open for ordinary cells. The number that counts as "many" is to be set before the test.
- Data used: new
- Status: open

### S5: A fixed list of matrices is a complete shortcut up to a tolerance that can be computed for each cell.
- Test: recovery of the built-in operator by the fixed list, below and above the computed limit; and the share of ordinary cells whose limit exceeds the S4 tolerance.
- Would sink it: a miss below the computed limit, or a limit too small to be useful for ordinary cells.
- Data used: new
- Status: open
- Wording agreed by the author, 2027-01-01.
- From the sandbox: every one of 2,000 random PDB cells had a limit above 7.7% strain, which certifies the 7.4% default. For the Niggli window the proved limit starts at 1.9% (generic triclinic), though no miss was seen up to 7.7%.

### S6: Near pseudo-symmetry and right angles, the list contains every alternative indexing, each with its price, so an ambiguity the cell cannot resolve is reported and never settled silently.
- Test: on pairs built near higher symmetry and near right angles, every alternative within the tolerance is listed, and the price of each matches the distance to the symmetry it would make exact.
- Would sink it: an alternative within the tolerance that is missing, or a price that disagrees with that distance.
- Data used: new, simulated
- Status: open
- Wording agreed by the author, 2027-01-01 ("the price list").

### S7: Searches in current use miss the true operator in exactly these cases.
- Primary target (author, 2027-01-01): reindexing built on Le Page's lattice-symmetry search. The Niggli window and the cctbx similarity search are tested alongside and reported whatever they show.
- Scope: kept broad; the fresh test decides (author, 2027-01-01). If some searches pass, S7 is narrowed to those that fail, and the passing ones are named.
- Test: the same pairs given to re-implementations of the searches in use (reimplemented from their papers): the lattice-symmetry pipeline, the Niggli window, the cctbx similarity search. Each one is recorded separately, whatever it shows.
- Would sink it: the searches find the true operator in these cases as reliably as the full list does.
- Data used: new, simulated
- Status: open
- From the sandbox: the lattice-symmetry pipeline missed 19 of 1,560 cases, all near pseudo-symmetry or right angles (a needle that idealises at 3 degrees to different lattices; stress cases; cases near two or three right angles). The Niggli window and the cctbx similarity search missed none. In 38 of 780 cases a pseudo-symmetry was cheaper than the true operator, so the cheapest candidate was wrong.

## Introduction
Flow (author, 2027-01-01): four steps, agreed. Every paragraph opens on a need or an opportunity. Points are PROPOSED unless marked.

### Paragraph 1: the need
- Opening sentence (author's words; wording agreed; 'series of crystals' changed to 'sets of lattices' by the author, 2027-01-01, since a series implies an order and there is none): Structural biology is moving from single crystals to sets of lattices: many structures of one protein, measured under different conditions and compared with each other.
- The object of study becomes a set of lattices, and comparing them needs every crystal indexed in one common framework.
- Serial crystallography is the first practical step of this kind, and it is in use now. Cite: GAP, original papers to check (candidate: Chapman et al., 2011).

### Paragraph 2: where the geometry makes it hard
- Opens on the opportunity: the geometry of a lattice fixes every indexing a cell allows, so the options can in principle be listed in full.
- Near a right angle or a pseudo-symmetry one lattice has several reduced cells, and frames of one crystal land in different ones (Figure 1, the photosystem II case).
- Geometry cited to the originals: Selling (1874); Delaunay (1933); Conway & Sloane (1992); Kurlin (2022) for the complete set of obtuse superbases; Andrews et al. (1980) for the instability of the Niggli cell; Andrews & Bernstein (2014) and Andrews et al. (2019) for boundary transformations; Flack (1987) for the coset.

### Paragraph 3: why current practice falls short
- Opens on what practice needs: one indexing per frame, consistent across the set.
- Reindexing built on Le Page's lattice-symmetry search (Le Page, 1982; Sauter et al., 2004) returns one answer behind an angular gate. Emphasis (author): it falls short, for three reasons, each shown in Results (S7):
  - two measurements of one crystal can idealise to different lattices, and the operator between them is then missing;
  - 3 degrees prices a twofold at 14.8% strain, several times the spread between crystals of one form, and the gate gives no cost for what it admits;
  - the gate is an angle, a unit foreign to the metric error of the data.
- Near pseudo-symmetry a wrong indexing can fit the cell better than the true one, so a single answer can be wrong.
- Failures are rare on average and close to certain for a form that sits near a reduction boundary, where frames land on either side (S9).
- Wording (author, 2027-01-01): dedicated heuristics that work in practice, each cited (NearCell in the photosystem II case; citation pending). No claim that they are built by hand. Other searches in use: Grosse-Kunstleve et al. (2002); error-stable Bravais determination: Oishi-Tomiyasu (2012).
- Serial indexing ambiguity resolved from intensities, candidate citation Brehm & Diederichs (2014), to check.

### Paragraph 4: what is needed, and the preview
- Opens on the opportunity (author, 2027-01-01): indexing is a geometric problem with a known solution, and it can be solved properly, once and for all, with methods that carry guarantees.
- Aim of the paper (author, 2027-01-01): a route with guarantees. For a reference cell the short list of reindexing operators is precomputed once, in advance. Two uses:
  - check: confirm that a heuristic's answer is in the guaranteed list, or find what it missed;
  - replace: use the complete list directly, at a higher cost, as the route to the answer.
- The existing heuristics work well in practice; this route adds the guarantee and a way to check them.
- The need that follows: the complete list of indexings the geometry allows, each with its price, so that the intensities decide among them and nothing is left to chance.
- The reduced cells of a lattice and the operators between them form a finite object, the Selling closure (the name is ours).
- Widening the closure of a reference to a tolerance fixed beforehand lists every reindexing operator within it, each with a price, and the list is guaranteed complete.
- A fixed set of matrices is a complete shortcut up to a limit computed for each cell; this explains why current shortcuts work and where they stop.
- What the reader should look for: the complete, priced list near pseudo-symmetry and right angles.
- No numbers from the Results appear here.

## Methods
(Author, 2027-01-01: the theory the results need is part of Methods, and Methods comes before Results. Definitions first, then procedures in the order of the results.)

### Definitions
(Order agreed 2027-01-01: each step needs the one before it. Author, 2027-01-01: distance first, then the groupoid, then the widened closure, which links the ball radius and the metric snap, shown in Figure 2b; the heavy maths goes to the appendices.)
0. How two unit cells are compared (author, 2027-01-01: one of the first things in Methods). The physical picture:
   - Take a ball in real space and carry it through the change from one cell to the other. It becomes an ellipsoid.
   - The squared axes of that ellipsoid are the eigenvalues of one metric whitened by the other. This does not depend on the basis, and it is the continuum strain of the lattice.
   - The price is the square root of the sum of the squared logarithms of those eigenvalues: the axis changes on a log scale, so stretching and shrinking count alike. It equals twice the logarithmic (Hencky) strain (cite Neff et al., 2016; Moakher, 2005; Bhatia, 2007).
   - The ball is round in ordinary Cartesian space, in angstroms. No orthogonalisation convention is needed: any choice maps one Cartesian frame to the other by a rotation times a pure stretch (polar decomposition); the ellipsoid comes from the stretch alone and the rotation drops out. Working with the metrics makes that split automatically.
   - Both directions (author asked, 2027-01-01): a ball of cell A carried to cell B, and a ball of cell B carried to A. The squared axes one way are the reciprocals of the other way, so on a log scale they only change sign. The price is therefore the same in both directions, needs no symmetrising, and is a true distance with the triangle inequality: the affine-invariant distance on positive definite matrices (cite Forstner & Moonen, 1999; Pennec, Fillard & Ayache, 2006; to check as originals).
   - Plain strain is not symmetric: a 10% stretch one way is a 9% shrink the other. That is why the earlier draft needs a lemma (A7 i) to pass from price to strain.
   - A limit on volume alone is not enough: a pure shear keeps the volume and flattens the ball.
   - The largest single axis change (the spectral norm) is the alternative reading, a limit on every radius of the ball; the sum of squares was chosen.
   - Possible simplification, to check against the proofs: one measure instead of two. The earlier draft admits cells by strain and prices by geodesic distance; both are this ellipsoid on different scales, and Lemma A7(i) converts between them.
1. The closure as a groupoid, exact cells only: groupoid.md. Operators cited to Kurlin (2022) and Andrews & Bernstein.
   - Definitions agreed on the call (author, 2027-01-01):
     - The object: a Niggli cell N and a group H of symmetry operators attached to it, anything from the full lattice symmetry (Le Page) down to the identity. No "assigned" or "assumed" symmetry; H is part of the object, and membership is decided by H alone.
     - Allowed metrics: the metrics that H leaves unchanged form a linear space V_H (for example four free parameters for a twofold along c, with two dot products forced to zero). The metric of N lies in V_H.
     - Symmetry-aware Selling reduction: build the superbase (the three vectors and minus their sum) and test the six dot products. A test is settled on V_H first: a dot product that vanishes identically on V_H is a forced zero, a true tie. Any other test is decided by the numbers, and a numerical zero that H does not force is accidental; the price and the widening handle those.
     - Closure of (N, H): Selling-reduce N, then take every move at a forced zero until nothing new appears, plus the relabellings. The nodes are the integer matrices (determinant ±1) that take N to these labelled reduced bases; one node is one labelled basis. The closure is finite and small; Delone's 24 sorts tabulate the patterns of zeros (International Tables A; Kurlin for the reduced cells per lattice type; both to check).
     - Arrows: from node M1 to node M2, the basis change M1 inverse times M2 (one convention, fixed once in Methods). A symmetry operator h of N, written in a node's own basis, is the conjugate M inverse times h times M. An arrow is a symmetry when, carried back to the Niggli basis, it is an element of H; membership in the orbit, not an equal metric, is the criterion.
     - Two closures, two groupoids: (N, H) gives one; (N, L), with L the full symmetry of the lattice, gives the other. Author's example: 3, 4, 7, 90, 90, 90 with H a twofold along c gives a monoclinic closure; the lattice's own sort gives the orthorhombic one. Forced zeros under H are zeros of the actual metric, so the first closure lies inside the second. Reindexing operators are the cosets of the first groupoid in the second: the title.
     - To settle: Brown's coset definition assumes a wide subgroupoid (same objects). The groupoid of (N, H) has fewer nodes. Check how the cosets are taken from a node of the smaller closure into all nodes of the larger one, so that the arrows to the extra cells, which are the alternative indexings, are kept. Restricting the larger groupoid to the smaller one's nodes would lose them.
     - Completeness of each closure for exact metrics rests on Kurlin (complete list of obtuse superbases) and on taking every forced tie; backed by the Lean check of the 6,096 set.
     - The identity need not be a node (author). For the record: a type 2 Niggli cell is already Selling-reduced; a type 1 cell never is, and no sign flip makes it so.
     - Reduction move (Selling 1874): where a pair i, j has a positive dot product, replace v_i by minus v_i and add the old v_i to the other two vectors; the sum of squared lengths drops, so the reduction ends. Ties at zero: Delone. Andrews & Bernstein only for the explicit matrices. To check against the originals.
     - Centred settings: all work is primitive; C versus I is a change of basis of the same lattice. A change of volume is outside scope.
     - Caveat for measured cells, one sentence in the text: the Niggli cell itself can flip near a boundary, so a Niggli reference does not remove the need to widen.
2. Why the exact closure fails for measured cells: a valid operator carries a slightly perturbed cell across a reduction boundary, and strict reduction folds it back, so the operator never appears (widening.md, Section 1).
3. Price and band (widening.md, Sections 2 and 3).
4. The widened closure: the boundary of the accepted region moves outward by the band, measured as strain on the metric (widening.md, Sections 4 and 5).
5. Why widening the reference alone is enough: pointer to the proof (Lemma A7 of the earlier draft; widening.md, Section 6).
5a. The widened closure, linking the two pictures (author, 2027-01-01): the ball of radius the band around the reference carries the guarantee; the metric snap (the nearest lattice carrying the cheap twofolds) and its cosets explain the list. Both shown in Figure 2b. The cosets explain the list (author, 2027-01-01: the ball carries the guarantee, the cosets of nearby symmetric lattices explain what it finds, as in standard reindexing). Already proved in the earlier draft (supporting information, Propositions A9 and A10):
   - A twofold's price is exactly twice the distance to the metrics it leaves invariant, and 2 sqrt2 artanh(sin delta) for obliquity delta. So a twofold enters the band epsilon exactly when an exact lattice with that twofold lies within epsilon/2 of the reference: the obliquity is tied to the ball radius (A9 i, ii).
   - For threefold, fourfold and sixfold axes the price is at most twice the distance, and the ratio is sqrt3, between sqrt2 and 2, and between 1 and sqrt3 only to first order (A9 iii). The reverse direction for these is first order, not exact.
   - A symmetric lattice at distance nu: its point group lies among the self-maps of price at most 2 nu, and with a gap in the prices above epsilon + 2 nu and epsilon at least 2 nu, the near-symmetries equal its point group (A10 v).
   - The candidates lie between two cosets of the reference's cheap self-maps, and equal one coset when the prices have a gap (A10 ii to iv).
   - Author, 2027-01-01: only twofolds are needed, since the lattice rotation group is generated by its twofolds. Two cheap twofolds generate a higher group; its lattice carries a larger groupoid with each twofold's lattice as a subgroupoid. Step outside the band to that lattice, take its cosets, and keep those priced within the band.
   - The factor of two in the earlier draft: a symmetric lattice at distance nu puts all its symmetries at price at most 2 nu (A10 v: nu out, nu back); two operators compose to at most the sum of their prices (A10 i), hence the window (epsilon, 2 epsilon] in the gap condition (A10 iii); a twofold's price is exactly twice its distance (A9 i).
   - Step-outside construction already in the earlier draft, in another norm: Theorem S4.5 (supporting information) sets every conorm at most 4 tau to zero, builds the exact closure of that idealised lattice, and keeps the members within the band; exact when the smallest eigenvalue exceeds 32 tau. It uses the L-infinity conorm band, not the strain, and it snaps zeros only, so pseudo-symmetries from equal conorms are not covered by it.
   - Open: a bound on the distance to the lattice that carries both twofolds, in the strain norm.
   - Coach's view (2027-01-01): a strain-norm version of S4.5 likely needs a condition on cell shape. A strain bound moves each conorm by at most eta |u_i||u_j| (Proposition A4), a band per slot, and the earlier draft shows the same snap with bands per slot fails on a needle. The guarantee does not need it: the ball and the enumeration carry it. The snap is needed only to explain the list by cosets.
   - Earlier note: every operator on the list comes from one exact lattice inside the ball only under the gap condition. Two cheap twofolds can each have their own nearby lattice with no single lattice in the band carrying both. State it as a condition, or prove a bound.
6. Figure 2, concept figure, both panels. Author's description, 2027-01-01; not to be made until the subclaims it serves are fixed.
   - Panel a, in two dimensions (why widening is needed):
     - take a 2D lattice and one cell; apply every possible operator and plot every conorm vector it produces, filling the conorm plane;
     - shade or outline the region the strict Selling closure accepts;
     - do the same for a related cell of the same lattice known to give problems (near a right angle);
     - show that related conorms lie just across the boundary: a conorm's nearest neighbour among the related cell's conorms falls outside the strict closure;
     - show that widening enlarges the accepted region so those pairs come back inside.
   - Panel b (why widening is enough, following the proof; author, 2027-01-01: also shows the metric snap, the nearest symmetric lattice inside or just outside the ball, whose cosets the list holds): same plane. Draw a ball of radius the band around the reference. Every reduced-cell region the ball reaches is kept; that is the widened closure. A new cell within the band of the reference lies inside the ball, so the region of its reduced cell is among those kept, and its operator is on the list.
     - Confirmed by the author, 2027-01-01: one ball around the reference, as above. To be checked against the written proof before drawing.
   - Note: a 2D cell has three vectors and three conorms, so the plane can be drawn on a triangle.

### Procedures
- Computing the widened closure. Procedure (author, 2027-01-01), in this order:
  1. Price the twofolds of the reference cell; those priced within twice the band generate the snapped group.
  2. Build the closure on the snapped metric with the symmetry-aware Selling reduction (ties only where the snapped group forces them; a small epsilon for rounding, Grosse-Kunstleve, Sauter & Adams 2004).
  3. Colour the arrows by H and take the cosets.
  4. Filter at the band, after the closure is complete. Pruning during the walk loses nodes that are reachable only through nodes above the band.
  - Illustrated on photosystem II (exhibits/psii_groupoid_example.md): one cell, 8 of 768 nodes within 8%, two indexings; two cells at 4%, where a snap at the band misses one indexing and a snap at twice the band finds all eight operators. This follows from C3; the numbers confirm it and prove nothing new.
- Reindexing and pricing
- Fresh simulated test pairs and the brute-force check
- Re-implementations of the searches in use, from their papers
- Real crystals for the tolerance test (source open)
- Census of the PDB crystal-form clusters (S8, S9): criteria fixed before counting; at risk, realized, band; Le Page failure rate per group.

## Results and discussion

### Result (author, 2027-01-01): the blind-face map of the Delone-sort graph
- The 24 Delone sorts and their 45 faces; 17 faces are blind (the reduced cell changes, the symmetry does not), the rest raise the symmetry. Blind faces lie only in triclinic, centred monoclinic and two orthorhombic sorts (exhibits/delone_graph.md, Figure: delone_graph.png). This map is the backbone of the Le Page result below; the triclinic case is its worked example.
- Appendix (author): a worked example for every edge, and for every corner where two faces meet (exhibits/delone_edge_examples).
- Open: centring labels of the monoclinic and orthorhombic sorts, against the International Tables.

### Result to place (author, 2027-01-01): when the closure gives more than Le Page
C5 is a result, following from C1, not a claim of its own (author). Where it goes is open.
- Statement: at a given tolerance, the Selling closure gives more operators than Le Page's search exactly when there is more than one coset within the band. That happens when the cell lies within the band of a reduction boundary that its symmetry does not force: some Selling parameter is near zero without the group making it zero, and a second reduced cell is in reach. Le Page sees only the twofolds, so it finds the group and stops.
- Condition on the Delone-sort graph: trouble arises when a path on the graph within the band uses a hop that is not a near-symmetry. Several small hops add up, so the cost is the geodesic distance to the end cell, not the cheapest single hop. It can be checked per cell by pricing the faces and asking whether any non-symmetry path fits within twice the band (C3).
- Procedure to generate problem cases synthetically:
  1. Pick a Delone sort and its symmetry group.
  2. Pick an edge whose face is not forced by that group, and place an exact cell on the face: that Selling parameter at zero, not forced there by the group.
  3. Push the cell off the face by a set price, from zero up to the band. Add noise only in the directions the group leaves free, so that Le Page sees exactly the group.
  4. For trouble over several hops, place the cell where two or more such faces meet.
  5. For each case, list the operators by brute force, by the closure, and by the Le Page search (re-implemented from the paper). Report the extra cosets against the offset: this gives the onset curve, which is the same first-order face-distance bound on the Delone graph as C4, applied to the non-symmetry faces.
- Would sink it: a case where the closure finds an extra coset with no non-symmetry face within the band, or where a non-symmetry face within the band gives no extra coset.
- Existing evidence: the sandbox pipeline's misses, 1 of 780 general and 10 of 120 stress cases, concentrated by case family. Photosystem II is not an example: its beta flip is a near-twofold, which Le Page at 3 degrees does find. An example needs an unforced face, not a near-symmetry.
(Order agreed 2027-01-01: the guarantee first; the PDB census last, where it shows how often the guarantee matters. Each section supports named subclaims; the map below is checked in every round.)

Claim-to-result map (sorted and agreed 2027-01-01)
| Claim | Earlier subclaims | Results |
| --- | --- | --- |
| C1 reindexing operators are cosets of the crystal's groupoid in the lattice's groupoid | S10 (S1 to Methods) | R1 |
| C2 every operator within the band is listed, and the list is complete | S2, S3 | R2 |
| C3 snapping at twice the tolerance, then filtering at the tolerance, is sufficient, and the factor of two cannot be dropped | S6 | R3 |
| C4 a realistic band keeps the list short | S4 | R4 |
| C5 heuristics in use miss the arrows between cells | S7 | R5 |
| supporting: the fixed-list shortcut | S5 (S1) | Appendix |
| C6 the problem is real in the archive | S8, S9 | R6 |

### R1. Even for exact cells, reindexing operators are cosets of the crystal's groupoid in the lattice's groupoid; arrows between different reduced cells lie in neither cell's point group
- Placement (author, 2027-01-01, tentative: "perhaps it should"): first in Results, since the complete list rests on it.
- States the expansion of the coset picture (Gildea & Winter 2018 as the one-object case) and points back to Methods (groupoid.md).
- Supports: S10
- Exhibit: planned: count of arrows between distinct reduced cells outside the reference's point group, on exact simulated lattices, by Bravais type; the monoclinic ring example as the worked case

### R2. For two measured cells of one lattice, the reindexing operators within the band form a finite list that can be computed, and the list is complete
- States the finding and points back to Methods (definitions and Figure 2).
- Workflow note (author, 2027-01-01): widening the reference once and reusing it is a shortcut in the workflow (S3), shown here and in Methods; it is not the claim.
- Supports: S2, S3
- Exhibit: planned: recovery of the built-in operator on the fresh simulated pairs, by case family, against brute force
### R3. The list within the band is one coset of the reference's loops priced within twice the band; near pseudo-symmetry and right angles every alternative is listed with its price
- Supports: S6
- Exhibit: planned: price list for pseudo-symmetric references; price against the distance to the nearby symmetric lattice

### R4. At a band set by the spread between crystals of one form, the list stays short
- Supports: S4
- Exhibit: planned: number of distinct indexings against the band

### R5. The list checks the heuristics in use: it confirms them in ordinary cases and catches what they miss near boundaries
- Supports: S7 (primary target: reindexing built on Le Page's search; the Niggli window and the cctbx similarity search reported alongside)
- Exhibit: planned: agreement and misses by method and case family

### R6. In the PDB, the cell leaves the indexing open for a minority of crystal forms, and for those forms a single answer fails systematically
- Supports: S8, S9 (census of the crystal-form clusters)
- Exhibit: Figure 1 (author, 2027-01-01): reindexing trouble in serial crystallography, built on a monoclinic crystal with beta close to 90 degrees. PROPOSED panels:
  - a: per-frame cells of one crystal form; near the right angle the reduced cell of each frame lands on one side or the other (c against a+c), so frames of one lattice come out in different cells.
  - b: the operators between those frames: not symmetries of the lattice, and absent from a symmetry-based list.
  - c: the complete priced list for the same frames, with every frame placed in the common frame or flagged for the intensities.
  Alternative considered: share of pairs with open indexings by Bravais type (kept for a later figure or table).
  Data: the real case from Aaron Brewster (author, 2027-01-01): photosystem II, P 1 21 1, beta close to 90 degrees. What the repository holds on it:
  - 2WSC, PSII, P 1 21 1: 120.7, 189.1, 129.4 A, 90, 91.2, 90 degrees (RCSB values, cached in the photosystem case study).
  - 4XK8, PSII, P 1 21 1: 165.6, 192.2, 175.1 A, 90, 91.4, 90 degrees (second reference in the same case study).
  - The photosystem case study: simulated serial frames of both cells with noise, alternative monoclinic cell choices per frame, a c-doubled contaminant; reduction flips under noise; reindexing back to the reference.
  - The serial reindexing benchmark: 200 frames around 2WSC, half in another valid cell choice, half straddling the reduction flip near the right angle.
  - A synthetic series derived from it: a=120, b=189.1 A, beta=91.2 degrees, c from 150 to 100 A, through a=c.
  - In every case the frames are simulated from the deposited cell. The per-frame cells of the real serial data are not in the repository.
  How it was resolved (author, 2027-01-01): bespoke code with a heuristic developed for the case; no formal guarantee. The software is called NearCell (Aaron Brewster). No publication for it turned up in a first search; to be cited as software if it is public, or as a personal communication with his permission.
  TODO: talk to Aaron Brewster about this case: what happened in the real data, whether the heuristic is published (to cite it) or may be described as a personal communication, whether the per-frame cells (or indexing results) can be shared for Figure 1, and how they may be credited.
- Exhibit: planned: share of forms at risk and realized, by Bravais type; failure of the Le Page-based search in each group against its overall rate

## Conclusions
- Reindexing by enumeration with a guarantee; selection among indexings left to the intensities.
- The tolerance is a physical input, set beforehand.
- The theory explains why current shortcuts work and where they stop.

## Appendix
- The fixed-list shortcut (author, 2027-01-01: moved here from Results): a fixed set of 6,096 matrices is a cheap, complete route up to a limit computed for each cell.
  - Supports: S1, S5
  - Exhibit: planned: the computed limit for typical, needle and plate cells; the thin plate where the fixed set misses

## Supporting information
- Full proofs; the Lean development and its trusted base
- The enumeration of the 6,096 matrices
- The closures of the 24 Delone sorts
- Every check, registered against the statement it verifies

## To do
- Lean check of the widening step (Lemma A7 of the earlier draft), postponed by the author 2027-01-01. Scope: the scalar bound (squares of l_i summing to at most eps^2 give squares of exp(l_i) - 1 summing to at most (exp(eps) - 1)^2); the carrying-over step as an abstract statement, in the style of the existing displacement proofs; the eigenvalue link on paper. Build route open: on the author's Spark, or here once the Lean release server, GitHub release downloads and the Mathlib cache are allowed.
- Talk to Aaron Brewster: the photosystem II case, the per-frame cells for Figure 1, NearCell and how to cite it.
- Groupoid cosets are standard mathematics, cited to the originals: Higgins (1971), Categories and Groupoids; Brown, Topology and Groupoids (cosets of a wide subgroupoid). Check editions and whether either is dedicated to crystallography (not expected).
- One targeted search for groupoids in the crystallographic literature before submission (author expects nothing; a referee will ask).
- Prior art found in a quick lookup (2027-01-01), to read in full and cite:
  - Flack (1987), doi:10.1107/S0108767387099008: twin laws as cosets of the lattice holohedry; the original reference for the coset idea (author agreed).
  - Kabsch (1993), doi:10.1107/S0021889893005588, XDS: same-volume cells from index combinations -1, 0, +1, the bounded unimodular search; the cctbx unimodular generator (cctbx.crystal.reindex, double cosets) is the same idea. See prior_art_indexing_programs.md and exhibits/unimodular_edges.md.
  - Larsen, Pang, Parrilo et al. (2020), Phys. Rev. Research 2, 013077, doi:10.1103/PhysRevResearch.2.013077: minimum-strain symmetrization of Bravais lattices. Close to the metric snap: nearest lattice of each Bravais type by minimum strain (Biot strain, Frobenius norm), solved as a semidefinite program over bases near a Minkowski-reduced one. Not the affine-invariant (log) distance; no cosets or reindexing in the part read.
  - Gildea & Winter (2018), Acta Cryst. D74, 405, doi:10.1107/S2059798318002978: indexing ambiguities as cosets within the lattice symmetry group, including accidental ones such as a monoclinic cell with beta near 90 degrees (abstract and snippets only).
  - Carpenter & Salje (1998), Eur. J. Mineral. 10, 693, doi:10.1127/ejm/10/4/0693: spontaneous strain against a high-symmetry parent (not read).
  - Pennec, Fillard & Ayache (2006), Int. J. Comput. Vision, doi:10.1007/s11263-005-3222-z: the affine-invariant distance, outside crystallography (not read).
  - Not found so far: the affine-invariant distance used for unit cells, a complete enumeration of reindexing operators under a tolerance, or pricing of cosets.
- Check the candidate citations against the original-paper rule: Chapman et al. (2011); Brehm & Diederichs (2014); for the distance, Forstner & Moonen (1999), Pennec, Fillard & Ayache (2006), Moakher (2005), Bhatia (2007).
- Choose the real crystals for the band (S4), and set the cut-off for "few" indexings before that test.
- Check Figure 2 panel b against the written proof before drawing.
- New title once the claims are fixed.
- PROVISIONAL (author, 2027-01-01; the author sees it as essential to the story): snap the metric, not the conorms. Average the measured metric over the group generated by the cheap twofolds; that gives the nearest lattice carrying all of them, with no basis involved, the symmetrised cell used in indexing. Build its exact closure and keep the members within the band. For one twofold the distance is exactly half its price (A9). Open: bound the distance when several twofolds combine; if the bound holds, the shape condition of the conorm version (needles and plates) may not arise. Would add: a way to compute the list without the ball enumeration, the list read as priced cosets of a named higher-symmetry lattice (the bridge to standard reindexing), and a name for the pseudo-symmetry behind each alternative. It is not needed for the guarantee.

## Next paper
- The applications paper: archive search and the sorted key, symmetry assignment, lattice comparison.
