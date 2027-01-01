# The Selling closure (theory paper, working title; to change once the claims are fixed)

Phase: claims
Gate passed: 2027-01-01
Round: 0
Official model or analysis version: to be named before the first formal test (the draft cites agentsg 0.5.0)

## Main claim
For two measured cells of the same lattice, every reindexing operator within a stated tolerance can be listed, each with its price, and the list is guaranteed complete.
(Prices added with the author's go-ahead, 2027-01-01)

- Would sink the paper: one pair of cells whose true operator lies within the tolerance but is missing from the list.
- Data set aside (neither set exists yet, so the sandbox has not touched them):
  - Simulated cell pairs with the true operator built in, for S1, S2, S3 and S5. Generated after the claims are fixed, run once, weighted towards needles, plates and cells near higher symmetry, checked by an independent brute-force search.
  - Real crystals the sandbox has not used, for S4. Source to be chosen.
- Carried over from the sandbox:
  - Decisions
    - The groupoid is the route to the claim: one short passage in theory, absent from the title, abstract and claim.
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

## Subclaims
### S8 (PROPOSED): In real crystal series, cells whose indexing the geometry leaves open are common.
- Test: on crystals the sandbox has not used, the share of same-form pairs with more than one indexing within the tolerance, and the share of cells near a right angle or a higher symmetry.
- Would sink it: such cells are rare. The share that counts as "rare" is to be set before the test.
- Data used: new (proposed: PDB entries released after the snapshot; the same set can serve S4)
- Status: open
- From the sandbox (exploratory, already seen): about one same-form PDB pair in thirteen left a priced alternative open at 7.4%; 21% of PDB entries had a higher lattice within Le Page's 3 degrees; mP cells near hP were almost always undecidable from the cell. These say what the cell cannot decide, not how often data were misindexed.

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
- Scope: kept broad; the fresh test decides (author, 2027-01-01). If some searches pass, S7 is narrowed to those that fail, and the passing ones are named.
- Test: the same pairs given to re-implementations of the searches in use (reimplemented from their papers): the lattice-symmetry pipeline, the Niggli window, the cctbx similarity search. Each one is recorded separately, whatever it shows.
- Would sink it: the searches find the true operator in these cases as reliably as the full list does.
- Data used: new, simulated
- Status: open
- From the sandbox: the lattice-symmetry pipeline missed 19 of 1,560 cases, all near pseudo-symmetry or right angles (a needle that idealises at 3 degrees to different lattices; stress cases; cases near two or three right angles). The Niggli window and the cctbx similarity search missed none. In 38 of 780 cases a pseudo-symmetry was cheaper than the true operator, so the cheapest candidate was wrong.

## Introduction
(Drafted by the coach from the gate decisions and the draft in manuscript/selling_reduction. Everything here is PROPOSED until the author confirms it.)
- Opening sentence (from the author's words, 2027-01-01; PROPOSED wording): Structural biology is moving from single crystals to series of crystals: many structures of one protein, measured under different conditions and compared with each other.
- The problem, stated with citations: geometric ambiguity in indexing is known (indexing ambiguity in serial data; Niggli-cell instability near right angles; pseudo-merohedry). How common it is in real series is shown in Results (S8).
- Aim: index every crystal of a series in one common framework, with a complete list of the options the geometry allows.
- Why it matters (author, 2027-01-01):
  - The object of study becomes a system or ensemble of crystals, so the indexing between crystals has to be consistent.
  - Serial crystallography is the first practical step of this kind, and it is in use now.
  - Where the geometry leaves more than one indexing open, the intensities decide. That only works if the list of options is complete, so nothing is left to chance.
  - Near pseudo-symmetry and right angles a wrong indexing can fit the cell better than the true one (38 of 780 sandbox cases).
- Prior work, cited to the original papers:
  - obtuse superbases and Selling reduction: Selling (1874); Delaunay (1933); Conway & Sloane (1992)
  - the complete list of obtuse superbases per Voronoi type: Kurlin (2022)
  - reduced cells and their instability: Niggli (1928); Krivý & Gruber (1976); Andrews et al. (1980)
  - boundary transformations between reduced presentations: Andrews & Bernstein (2014); Andrews et al. (2019)
  - lattice symmetry by twofold search: Le Page (1982); Sauter et al. (2004)
  - unit-cell similarity search: Grosse-Kunstleve et al. (2002)
  - error-stable Bravais-lattice determination: Oishi-Tomiyasu (2012)
  - operators between settings as a coset of the symmetry group: Flack (1987)
  - GAP: the original papers for serial crystallography and for its indexing ambiguity; candidates to check: Chapman et al. (2011), Brehm & Diederichs (2014)
- What the reader should look for: the complete, priced list of indexings near pseudo-symmetry and right angles, handed to the intensities.
- Expected conclusion: reindexing becomes an enumeration with a guarantee; choosing among the listed indexings is left to the intensities.

## Theory (PROPOSED section; the journal may prefer it inside Methods)
- The Selling closure of a lattice: its reduced cells and the operators between them. One short passage on the groupoid, as the route.
- Strain and price: the two measures of mismatch, both independent of the basis.
- The widened closure of a measured cell.
- Proofs in the appendix and supporting information.

## Results and discussion

### Ambiguous indexing is common in real crystal series
- Supports: S8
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
  TODO: talk to Aaron Brewster about this case: what happened in the real data, whether the per-frame cells (or indexing results) can be shared for Figure 1, and how they may be credited.
- Placement: first, because it shows the problem

(Order by importance for the rest. Headings state the finding each subclaim would establish; all pending their tests.)

### Widening the reference lists every reindexing operator within the tolerance
- Supports: S2, S3
- Exhibit: planned: recovery of the built-in operator on the fresh simulated pairs, by case family, against brute force

### Near pseudo-symmetry and right angles, every alternative indexing is listed with its price
- Supports: S6
- Exhibit: planned: price list for pseudo-symmetric references; price against the distance to the nearby symmetric lattice

### Searches in current use miss operators in these cases
- Supports: S7
- Exhibit: planned: recovery by method and case family, one row per search

### At a tolerance set by the spread between crystals, few indexings remain
- Supports: S4
- Exhibit: planned: number of distinct indexings against tolerance on unused real crystals

### A fixed set of 6,096 matrices is a complete shortcut up to a limit computed for each cell
- Supports: S1, S5
- Exhibit: planned: the computed limit for typical, needle and plate cells; the thin plate where the fixed set misses

## Conclusions
- Reindexing by enumeration with a guarantee; selection among indexings left to the intensities.
- The tolerance is a physical input, set beforehand.
- The theory explains why current shortcuts work and where they stop.

## Methods
- Computing the widened closure
- Reindexing and pricing
- Fresh simulated test pairs and the brute-force check
- Re-implementations of the searches in use, from their papers
- Real crystals for the tolerance test (source open)

## Supporting information
- Full proofs; the Lean development and its trusted base
- The enumeration of the 6,096 matrices
- The closures of the 24 Delone sorts
- Every check, registered against the statement it verifies

## Next paper
- The applications paper: archive search and the sorted key, symmetry assignment, lattice comparison.
