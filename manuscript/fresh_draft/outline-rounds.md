# Outline rounds: The Selling closure (theory paper)

## Gate, 2027-01-01, agentsg commit b824e3a

Phase: sandbox to claims
Source material: manuscript/selling_reduction/zwart_selling_reduction.tex (17 pp. draft, 27 Oct 2026) and its supporting information; the applications paper in manuscript/submission/ is its sequel and stays out of scope.

Claim as understood: for two measured cells of the same lattice, every reindexing operator within a stated tolerance can be listed, each with its price, and the list is guaranteed complete.

Decisions
- The theory paper goes through the gate; the applications paper waits.
- Measured cells and the widening are in scope; the exact case alone is too narrow.
- The groupoid is the route to the claim, not the claim.
- The tolerance must be fixed beforehand from something outside the indexing problem, or the guarantee is empty (S4).
- The guarantees must translate into a shortcut that works in practice (S5).
- Pseudo-symmetry and cells near right angles are the core cases, kept in the paper (S6, S7).
- S7 is kept broad; the fresh test decides, and each existing search is recorded separately.
- The formal test uses new simulated pairs generated after the claims are fixed, and real crystals the sandbox has not used for S4. The 1,560 development cases and the PDB numbers in the draft do not count.

Open before formal tests
- Name the official version of agentsg for the numbers.
- Choose the source of unused real crystals for S4.
- Set, before the S4 test, how many indexings count as "few".
- New title once the claims are fixed.

Declined by the author: none.

## Outline drafted, 2027-01-01

The author declared the sandbox done and asked for the outline. The coach filled the template from the gate decisions and the earlier draft; every section is proposed until the author confirms it. Results are ordered by importance: the guarantee, the price list, the failure of current searches, the meaningful tolerance, the shortcut.

## Introduction: why the work matters, 2027-01-01

Author's answer, summarised: structural biology is moving from single crystals to series of crystals of one protein under different conditions; serial crystallography is the first practical step; comparison needs consistent indexing in a common framework; the listed options must be complete so that the intensities can settle any geometric ambiguity and nothing is left to chance. Recorded in the Introduction; the opening sentence is a proposed wording of it.

## The problem has to be shown, 2027-01-01

Author: the opener shows why; the paper must also show that this really is a problem. Proposed S8 (ambiguous indexing is common in real series), tested on PDB entries released after the snapshot, which also gives unused data for S4. The sandbox PDB numbers stay exploratory.

## Figure 1, 2027-01-01

Author: Figure 1 decides whether the paper is read; it must show reindexing trouble in serial crystallography, on a monoclinic case with beta close to 90 degrees. The earlier example was synthetic (beta = 91.2 degrees); data source for Figure 1 open.

## Correction, 2027-01-01

The beta-near-90 cell (PSII, 2WSC: 120.7, 189.1, 129.4 A, beta 91.2 degrees) comes from a real case the author received from Aaron Brewster; the coach had called it synthetic. The frames built on it so far are simulated. TODO added: talk to Aaron Brewster about the real data behind Figure 1.

## Introduction flow, 2027-01-01

Author: the introduction states the problem, explains the issue, then previews the approach. Laid out as three paragraphs: need, issue, preview. The issue lands on one point: one answer can be wrong near pseudo-symmetry, and a complete list lets the intensities decide.

## Le Page, 2027-01-01

Author: the paper must hammer home that reindexing schemes based on Le Page lattice symmetry fall short. Made the primary target of S7 and a stated point of the introduction, with three mechanisms to be shown in Results. Sandbox support so far: the pipeline missed 19 of 1,560 cases, all near pseudo-symmetry or right angles.

## Why a low miss rate matters, 2027-01-01

Author: the Le Page-based pipeline misses few cases, but they sit in a small subset, and perturbative series (ligands, pH titrations) push crystals into it, through large lattice changes or phase transitions. Proposed S9 to show this on real series; added to the issue paragraph of the introduction.

## Correction to S9, 2027-01-01

Author: the claim is not that perturbations drive crystals into pseudo-symmetry. It is that, for a form already near pseudo-symmetry, the perturbations lock the series in, so the 1-2% marginal failure rate becomes close to 100% conditional on that form. S9 rewritten as marginal against conditional rate; the author has data for the test.

## Data for S9, 2027-01-01

Author: has looked across the whole PDB and seen deposition groups where this appears to happen. These are already seen, so they cannot be the formal test as they stand; routes recorded in S9.

## S9 is Aaron Brewster's case, 2027-01-01

Author: the conditional failure is not a perturbative series; it is the real photosystem II serial case, where frames of one form land on either side of the reduction cone through packing differences or other causes. S9 rewritten around that case, which is also Figure 1. PDB deposition groups stay as possible exploratory examples.

## S9 becomes a census, 2027-01-01

Declined by the author: a fresh held-out test for S9. Reason: the claim is inspired by real use cases, and the question is how often the situation occurs. Replaced by a census over all PDB crystal-form clusters, with the criteria fixed from theory before counting. Author's criterion: the widened closure of the reference has more members than the exact closure. Proposed alongside: a realized count (members split across the boundary) and the cluster's own spread as the band.

## How the photosystem II case was resolved, 2027-01-01

Author: solved with bespoke code and a heuristic developed for it, with no formal guarantee. Added to the issue paragraph and to the Aaron Brewster to-do (citation or personal communication).

## Order of work, 2027-01-01

Author: no computing until the outline of the introduction and the structure of the argument are done. The S9 census waits.

## NearCell, 2027-01-01

Author: the heuristic in the photosystem II case is Aaron Brewster's software NearCell. No publication found in a first web search; citation route goes on the Aaron to-do.

## Introduction in four steps, 2027-01-01

Author agreed the four-step structure: need; where the geometry makes it hard (Figure 1); why current practice falls short (Le Page, conditional failure, bespoke heuristics); what is needed and the preview.

## Framing of practice, 2027-01-01

Author: cite the existing tools as dedicated heuristics that work in practice, without saying they are built by hand. The preview opens on the opportunity: a geometric problem with a known solution, solved once and for all with guarantees.

## Aim of the paper, 2027-01-01

Author: the paper shows a route with guarantees. The list of reindexing operators for a reference cell is precomputed once; it serves to check heuristic answers, or it is used directly as the complete, more expensive route.

## The claim from the reference side, 2027-01-01

Author: the capability is a guaranteed list of operators, built from a single reference cell, that finds all cells within a price band; once the reference is fixed, everything within it can be enumerated. Proposed as a rewording of the main claim; this is what S3 (widening the reference alone) supplies.

## Results structure proposed, 2027-01-01

Author moved on to the results. Proposed six sections following the aim: R1 the problem in the PDB (S8, S9, Figure 1); R2 the guarantee from one reference (S2, S3); R3 the price list (S6); R4 the band (S4); R5 checking the heuristics (S7); R6 the cheap route (S1, S5). The reference-side rewording of the main claim still awaits the author.

## Results order, 2027-01-01

Author agreed: guarantee first, the PDB census last. Results renumbered R1 to R6, with a claim-to-result map; every subclaim S1 to S9 maps to one result section.

## Reference-cell wording declined, 2027-01-01

Declined by the author: rewording the main claim around a single reference cell. Reason: the reference cell is a shortcut in the workflow, not the claim. The main claim stays as agreed; R1's heading now states the claim, with the reference shortcut as a workflow note.

## Definitions before findings, 2027-01-01

Author agreed: the guarantee builds on the price and the band, so both are defined in the Theory section; Results hold findings only, in the order guarantee (finite and complete), price list, band, heuristics, shortcut, census last.

## Theory folded into Methods, 2027-01-01

Author: the theory the results need is part of Methods. The Theory section is gone; Methods now sits before Results, definitions first, then procedures.

## Groupoid section, 2027-01-01

Author asked for a definitions-and-flow section on the groupoid, for exact cells only, as a refresher and to fix how the closure is built. Drafted in groupoid.md; measured cells to follow separately.

## Exact case cited, widening drafted, 2027-01-01

Author: for exact cells the operators come from Kurlin and Andrews-Bernstein, cited; that keeps the exact case short. Widening drafted next as definitions and flow (widening.md).

## Widening figure described, 2027-01-01

Author described a figure to make widening intuitive: panel a in 2D, all conorms from all operators for one cell and for a related problem cell, the strict closure region shaded, related conorms falling just outside, widening bringing them in. Panel b undecided. Recorded as a descriptor under R1; nothing drawn.

## Methods order and Figure 2, 2027-01-01

Author agreed the chain in Methods: exact groupoid, why exact fails, price and band, widening, why widening the reference is enough, then Figure 2. The widening figure moved from R1 to Methods as Figure 2; panel b shows why widening is enough, following the proof. Census procedure added.

## Figure 2 panel b confirmed, 2027-01-01

Author confirmed: one ball of radius the band around the reference; every reduced-cell region it reaches is kept.

## Lean for the widening step, 2027-01-01

Author: formalise the widening-the-reference step (Lemma A7 of the earlier draft) in Lean before going further; until then the methods are not trusted. The existing Lean development leaves A6 and A7 out because Mathlib lacks a usable matrix logarithm. Proposed scope: (1) the scalar core of A7(i): reals l_i with sum of squares at most eps^2 give sum of (exp l_i - 1)^2 at most (exp eps - 1)^2; (2) A7(ii) as an abstract statement about congruence-invariant strain and distance, in the style of Displacement.lean; (3) the identification of strain and distance with the eigenvalue formulas stays on paper. Lean and the Mathlib cache cannot be reached from this workspace.

## Lean postponed, 2027-01-01

Author postponed the Lean check and asked for it as a to-do. A To do section now collects the open items. Author confirmed the groupoid is a vehicle, not a main result.

## Cosets as explanation, 2027-01-01

Author asked whether the twofold's delta is tied to the ball radius in the earlier draft. It is, exactly for twofolds (A9 i, ii): price = 2 x distance to the fixed metrics = 2 sqrt2 artanh(sin delta). Higher orders only to first order (A9 iii). A10 gives the coset sandwich and equality under a price gap. Recorded as Methods step 5a; the reverse direction in general stays open.

## Stepping outside the band, 2027-01-01

Author: twofolds generate the holohedry; step outside the band to the lattice carrying both cheap twofolds, take its groupoid and cosets, filter by price. Checked the earlier draft for the factor of two: A10 v (2 nu), A10 i and iii (2 epsilon window), A9 i (twofold = 2 x distance). The step-outside construction exists as Theorem S4.5 at 4 tau in the L-infinity conorm band, zeros only. A strain-norm bound for the lattice carrying both twofolds is open.

## How cells are compared, 2027-01-01

Author: the comparison of two cells goes first in Methods, as a physical picture: a real-space ball becomes an ellipsoid; the price is the root sum of squared log axis changes (sum of squares chosen over the largest axis change; volume alone rejected). The metric snap replaces the conorm snap on the to-do; the author sees it as essential. Whether one measure can replace two is to be checked against the proofs.

## Methods opens on the comparison of cells, 2027-01-01

Author confirmed Methods starts with how two cells are compared. Added: the Cartesian ball and the polar decomposition (no orthogonalisation convention), and the symmetry of the price between A to B and B to A (reciprocal axes, sign flip on the log scale); plain strain is not symmetric.

## Prior art, 2027-01-01

Author suspected the metric snap and ball picture are published. Quick lookup: Larsen et al. 2020 (minimum-strain symmetrization of Bravais lattices) is close prior art for the metric snap; Gildea & Winter 2018 frame indexing ambiguity as cosets, including beta near 90 degrees. No prior use found of the affine-invariant distance for cells, or of a complete, priced enumeration of reindexing operators. Recorded in To do.

## Groupoid promoted, 2027-01-01

Author: the paper shows that reindexing operators, even on idealized cells, live on the groupoid and not in the group. Gildea & Winter's coset picture is the one-object case; the groupoid is an expansion of it, not a complement. Author agreed to promote this to a subclaim: S10 added (PROPOSED). The earlier decision that the groupoid is only a vehicle is superseded. Open: where it sits in Results, and whether it enters the title or abstract.

## S10 placement, 2027-01-01

Author, tentatively ("perhaps it should"): S10 comes first in Results. New R1 added for it; the earlier R1–R6 are now R2–R7 in the outline, widening.md and groupoid.md.

## Main claim replaced, 2027-01-01

Author: the paper's message has changed. The groupoid is no longer a vehicle but the point: reindexing operators live on a groupoid, and the coset mechanism carries over to it. For measured lattices the equivalent of Le Page's delta is needed; the price plays that role. Author's line: "re-indexing operators are cosets between groupoids." Tightened, with the author's yes: "Reindexing operators are cosets of the crystal's groupoid in its lattice's groupoid." The earlier claim is kept in the outline as superseded; the guaranteed priced list becomes its consequence for measured cells. Title and abstract held until later (author).

## Title, 2027-01-01

Author: the name "Selling closure" goes away as a headline; no terms are coined. Cosets of a wide subgroupoid are standard (Higgins 1971; Brown), built for topology, not crystallography. Title agreed: "Reindexing operators are the cosets of a crystal's symmetry within the groupoid of its lattice's reduced cells."

## Sets of lattices; coset result as top subclaim, 2027-01-01

Author: the introduction stands. "Series" implies an order and there is none, so "series of crystals" becomes "sets of lattices" (Claude advised against "ensemble", which means ensemble refinement in crystallography). The coset result is one of the top claims: S10 rewritten to state it and moved to the top of the subclaims; R1 and the map follow.

## Argument rebuilt, 2027-01-01

Author's steps: (1) cosets of groupoids; (2) exact lattices, structure known from the Selling closure operators (enumeration is a multiplication table, Methods); (3) the same between different measured cells via the widened closure; (4) PROPOSED: snap to the higher symmetry within twice the band, then filter back to the band (triangle inequality on the symmetric price). Open points on (4): uniqueness of the symmetry within 2 delta, which factor of two (A9, A10), and the bound for several twofolds.

## Claims sorted, 2027-01-01 (author away; PROPOSED until he agrees)

Author asked for the claims sorted, step by step, clean and simple. Done as C1 to C6 with a map to the earlier S numbers. The three open points on the "snap at twice the band" step:
- Factor of two: counted once, on loop prices. Every operator within delta lies in one coset of A's loops priced within delta + p0 ≤ 2 delta (A10, triangle inequality). In distance to the symmetric lattice that is delta (A9). The route "within delta of B, so within 2 delta of A" counts distances and reaches 4 delta in price. Tight example: B symmetric under a twofold, A at delta.
- Uniqueness: the guarantee never uses the snap. The snap is named only when the loop prices show a gap, where the loops form a group and the snap is unique.
- Several twofolds: the open bound touches the label only; stays provisional.
Old S1 to Methods (author: multiplication table). Old S5 flagged as a Methods or SI candidate.

## Sorted claims agreed, 2027-01-01

Author: "I think this is all good. Commit this." C1 to C6, the factor-of-two resolution and the map are agreed. Still open: old S5 to Methods or SI.

## Shortcut to the appendix, 2027-01-01

Author: the fixed-list shortcut (old S5, with S1's 6,096 set) goes to the appendix. Removed from Results; the census is now R6.

## C1 definitions, 2027-01-01

Author: reference basis is the Niggli cell; nodes are the matrices that the Selling reduction of the Niggli cell yields (the Selling closure); one node is one labelled reduced basis of one lattice. The identity need not be a node. Checked: type 2 Niggli cells are already Selling-reduced; type 1 never, and no sign flip fixes that (the voice assistant's flip was wrong and is dropped).

## Symmetry-aware closure, 2027-01-01

Author: the object is a Niggli cell with a group H of symmetry operators attached (Le Page's full symmetry down to the identity); no "assigned" symmetry. Ties come from the symmetry, not from the numbers: a dot product counts as zero only when H forces it to zero on the space of metrics H allows. This is a symmetry-aware Selling reduction. The closure of (N, H) and the closure of (N, L) give two groupoids, the first inside the second; reindexing operators are its cosets (author's 3, 4, 7 orthorhombic example with a twofold along c). Open: the wide-subgroupoid condition in Brown's coset definition.

## Worked example, 2027-01-01

Author asked for the two-groupoid picture worked on the pseudo-symmetric PSII cell. exhibits/psii_groupoid_example.{py,md,txt}: band 7.4%, snapped group mmm (gap: next loop 19.69% > 14.8%), 768 nodes, 192 cosets of 2/m, two indexings within the band (0% and 5.92%, matching A9).

## Band filter, 2027-01-01

Author: eliminate everything above the band; closure at 8%. Result: 8 of 768 nodes, 2 clusters, exactly K applied to N. A walk pruned at the band reaches only 2 nodes, so elimination must follow the closure.

## Twice the band shown on real numbers, 2027-01-01

Author asked to show the 2 delta point. psii_two_delta: A at 91.2 deg, B at 90 deg, band 4%. Brute force: 8 operators, all 2.96%. Snap at the band finds 4 (misses one indexing); snap at twice the band finds all 8.

## Procedure fixed, 2027-01-01

Author agreed: snap at twice the band, build the closure, colour by H, filter at the band after the closure. Written into Methods, Procedures.

## C1 proof route and C2 wording, 2027-01-01

C1: citations plus one lemma; the closure exceeds the symmetry group whenever a Selling move or relabelling is not a symmetry; exhaustive check over the 24 Delone sorts on symbolic metrics (Lean candidate). The argument: Le Page at twice the band gives the group, the closure gives the indexing solutions, the cosets of H give the operators.
C2 reworded without coined terms and agreed: "For a reference cell and a tolerance on the affine-invariant distance between metric tensors, every reindexing operator to a cell within that tolerance lies in a finite list computed from the reference alone."

## C3 reworded, 2027-01-01

Author: the two delta / one delta point is the claim. C3 now reads: "Snapping at twice the tolerance, then filtering at the tolerance, is sufficient, and the factor of two cannot be dropped." Caveat recorded: the proof covers all loops within twice the tolerance; the procedure uses the twofolds among them (exact for twofolds, first order for 3, 4, 6).

## C3 completeness, 2027-01-01

Author: the snapped symmetry can sit more than twice the tolerance away (combined effect of several twofolds), and that does not matter, because the filter at the tolerance follows; completeness stays. Recorded under C3, with the one condition completeness needs: the group must contain every loop priced within twice the tolerance, guaranteed by generating it from all such loops (finite, A6/A7), not only the twofolds.

## C4 band, 2027-01-01

Author: set C4's band at Le Page's typical maximum of 3 degrees (about 14.8%); the test counts indexings at that band. Cell set and the cut-off for 'few' still open.

## C4 exploratory sweep, 2027-01-01

Author asked for a sweep over lattice types with perturbations, at 3 deg (and 1 deg, agreed on the call). exhibits/c4_band_sweep.{py,md,txt}. At 3 deg the list is the lattice symmetry up to p = 4%; PSII gives its pseudo-orthorhombic 8; the needle grows to 40 to 54. Procedure equals brute force everywhere once the search range covers entries of 2. Exploratory, not the formal test.

## Extreme real cells, 2027-01-01

Author asked for real extreme cells (fats, silver behenate, plates). extreme_cells_sweep.md: silver behenate 30 operators at 3 deg (symmetry 2), 4 at 1 deg; fats held at symmetry by centring; plates at symmetry (coronene one pseudo-symmetry at 3 deg). Search now exact (length-bounded, no range limit); procedure agrees everywhere.

## C4 worked extremes, 2027-01-01

Author: fats, silver behenate and plates are the worked extremes for C4; pseudo-symmetric cases in the middle are to be found. Candidates recorded in the outline; cells not yet taken.

## C4 proof plan locked, 2027-01-01

Author: derive the onset on the Delone-sort graph, one first-order price-to-face bound per edge type, the price being the geodesic distance; tested on the needles and plates.

## C5 as a result, 2027-01-01

Author: C5 is a result that follows from C1. Written up as a result to place: the closure exceeds Le Page when a path on the Delone-sort graph within the band uses a non-symmetry hop; procedure to generate such cases synthetically from unforced faces. Placement open.

## First C5 synthetic case, 2027-01-01

Monoclinic face case (exhibits/c5_face_case.md). The face turned out to be a hidden tetragonal lattice, so the naive Le Page miss is not fair. Finding: in mP every unforced zero raises the lattice symmetry, so Le Page sees every ambiguity near mP; real trouble must come from faces that raise no symmetry (triclinic accidental zeros, possibly centred monoclinic sorts). Le Page baseline must include the conventional-cell step.

## Delone-graph hubs, 2027-01-01

Author asked for the problematic hubs on the Delone-sort graph. Built from scratch (exhibits/delone_graph.md): 24 sorts, 45 edges, 17 blind. Hubs: triclinic (6 of 6 faces blind, chain of three sorts), centred monoclinic (S17 all four faces blind), orthorhombic S11/S12 (blind by order, probably safe after conventional-cell standardisation). mP, tetragonal and higher have no blind faces.

## Triclinic accidental-zero case, 2027-01-01

Author asked whether the method gains anything over widening Le Page, and to make the triclinic case happen. exhibits/c5_triclinic_case.md: frames across an accidental gamma = 90 face Niggli-reduce to type I vs type II cells; the 2 true operators (0.4 to 12%) are missed by Le Page at 3, 5 and 10 deg; widening adds only a spurious twofold. Cell-distance searches not yet tested on it.

## Worked examples for every edge; multi-step hops, 2027-01-01

Author: the blind-face map is a result; the appendix gets a worked example for every edge. Built for all 45 edges and all corners (exhibits/delone_edge_examples.md), clean cells only. Le Page sees a near-symmetry on all 28 raising edges and on none of the 17 blind ones. Multi-step: the only double-blind corners are 3 in the generic triclinic sort (opposite Selling parameters both near zero): frames split over 3 reduced cells and Le Page sees nothing.

## agentsg baseline on the edges, 2027-01-01

Author: the lattice symmetry and coset code is in agentsg; re-run the edge examples through it. Result (exhibits/agentsg_baseline_edges.md): blind cases complete 8, none 10 at both tolerances (misses: all six aP S22->S23, mC S16/S17->S19, triclinic case); raising complete 26 of 28 when widened (tI->cF S05/S06->S02 missed, to inspect).

## Prior art, indexing programs, 2027-01-01

Author asked for the reindexing choices of MOSFLM (Powell), DENZO and XDS. Notes in prior_art_indexing_programs.md. Headline: all three test the 44 IT A lattice characters; XDS alone avoids fixing one reduced cell and searches a -1/0/+1 neighbourhood of same-volume cells, the nearest prior art to the closure.

## Bounded unimodular search, 2027-01-01

Author: implement the unimodular search with a settable maximum entry (2 and beyond), and check whether the generator exists. cctbx has scitbx.math.unimodular_generator(range) (det +1); agentsg has only the fixed 480 {-1,0,1} set. Re-implemented. Blind 18/18 at range 1; raising 17, 25, 28 of 28 at ranges 1, 2, 3; entries of 3 needed. Flack and Kabsch added to the outline prior art.

## Outline locked, 2027-01-01

Author: "lock this in as the final outline." Structure: Introduction (four steps); Background (price, Flack cosets, groupoids, reduction; no claims); Methods (tie rule, closure, procedure, Delone graph and face generator, baselines, real crystals, census); Results C1 to C6; short Discussion; Appendix (proofs, 6,096 shortcut, every edge); SI (code). Premise: groupoid cosets, not group cosets; baselines as context, not a contest; NCDist is related work only.

## Outline v2, 2027-01-01

From the call: Delone graph and its raising/blind table to Background (not claimed new; likely in Andrews & Bernstein, else a lookup table). C5 recast: raising edges are group-subgroup steps governed by cosets, blind edges are groupoid steps; mixed paths compose; blind pairs under a shared supersort factor through the supergroup, recovered by group methods once the snap reaches that face. Author: a wide enough snap always gets there, so the 6,096 list always holds the answer, far smaller than a range-3 search. Multiple-scoring point from intensities deliberately left out of the paper (author).

## Outline v2 deduplicated, 2027-01-01

Author: deduplicate; the 6,096 list goes into Results, as a to-do. Premise no longer repeats intro step 3; Methods procedure lists steps and points to C3 for tolerances; the 6,096 point is its own result (to do), the cost remark moved there from Discussion; Appendix keeps only the listing.

## Outline v3, 2027-01-01

Author: put the deduplicated version into v3. outline_v3.md holds it; outline_v2.md restored to its state before deduplication.

## Outline v4, 2027-01-01

Author agreed to four fixes: NCDist as related work in Background; the fixed list contains C2s list for every reference; the C5 supergroup explanation marked to check; PSII shows why it is hard, a triclinic blind face shows the failure. Author: the 6,096 result is algebraic, so it gets a proof, with the edge cases as illustration.

## v4 intro step 3, 2027-01-01

Author: yes, narrow step 3; "in reach" is relative to the Le Page delta.

## Figure 1 from the C2 check, 2027-01-01

Author: check that the claimed misses are real; list what works as Figure 1. 2,104 real C2 candidates checked; Le Page misses 2,099; cosym misses about 720 at either tolerance; all miss 714, listed in exhibits/figure1_candidates.csv and named as Figure 1 in outline v4 intro step 3.

## Cross-face pairs matched, 2027-01-01

Author: reindex five cross-face pairs to one cell and origin/symmetry match with agentsg. Reduced cells differ in all five (flip R priced 1.4-2.9%), but the flip is the identity in the conventional C2 setting; deposited structures already share one indexing (RMSD 0.55-1.02 A, origin 0). The blind face is a = b of the C-centred cell; it bites only for methods working in the reduced primitive cell before symmetry is assigned. Figure 1 claim to be narrowed accordingly (decision for the author).

## Theory: gauge versus surviving faces, 2027-01-01

Author: we need the theory to explain the matched pairs. theory_symmetry_adapted.md: the conventional basis is chosen from H first; across a face the conventional flip is T = P_A g P_B^-1, in H when the conventional basis does not jump (gauge face), in N(H) minus H otherwise (surviving face). Tested: all 447 cross-face C2 pairs give T in 2/m. Prediction: oI blind faces gauge, mC gauge except at cell-choice boundaries, aP all survive. Outline not yet changed.

## Shared supersorts of blind pairs, 2027-01-01

Author asked which nodes are not joined by a one-step up-and-down supergroup relation. Using raising faces plus equality links as one-step up: none of the 8 distinct blind pairs has a common one-step supersort. Nearest shared ancestors: oI11/oI12 with oI14 via cF02 (2 up + 1 up); mC16/mC17 with mC19 via tI06 (2+1); mC18 with mC21 via tP07 (2+1); mC17 with mC21 via cF02 (3+2); aP23 with aP24 via oP15 (2+1); aP22 with aP23 none within 3 steps (aP22 has no step up at all). Consequence: the C5 line that baselines catch blind cases by factoring through a shared supersort is not supported at one step; the 8 caught cases came from Niggli cell-choice transforms. To revise in outline v4.

## C5 revised in outline v4, 2027-01-01

Author: yes, rewrite the supergroup point. C5 now states that no blind pair shares a one-step supersort, gives the nearest shared supersort per pair, and credits the baseline catches to Niggli cell-choice transforms; intro step 3 and the to-do updated to match.

## Group versus groupoid, 2027-01-01

Author: after assignment it is group theory, apart from P1. Written into theory_symmetry_adapted.md (paper section) and outline v4 intro step 4: groupoid problem before assignment in every system; group problem with a tolerance after, except P1 and possibly monoclinic cell-choice walls; C3 and the priced list still matter after assignment.

## Outline v5, 2027-01-01

Author: the intro must change; this matters only when reindexing is done without assigned symmetry, in P1 by choice or physics; a serial PX problem; unclear whether it makes a difference for PDB structures. v5: premise narrowed to P1 reindexing; intro rewritten around serial P1 indexing, Figure 1 to be the 2IVU serial simulation; C6 recast as exposure, no claim on deposited structures.

## mC blind faces under the IT rule, 2027-01-01

Author: IT rules, always. Test (exhibits/mc_conventional_test.md): all six mC blind faces are gauge under the IT C 1 2 1 rule, on worked examples and 1,535 sampled points, no ties. Theory note and outline v5 updated: after assignment only P1 needs the groupoid. Proof of the rule-boundary argument still to write.

## Proof for the mC case, 2027-01-01

Author: numerical trial is not proof; derive it. theory_mc_it_rule.md: the IT C2 cell depends only on |b|, the net metric and the centring class; its only ties are r = 0 in class (1,1) (exact check, exhibits/mc_it_rule_ties.py), 2a.c = -|a|^2, and a.c = 0; each tie admits a reflection that keeps the centring, raising 2/m to mmm. Hence blind mC faces are gauge off raising walls. Notes relabelled: sampling is evidence, the proof awaits the author and a check of the rule against IT A.

## Literature check on the mC rule, 2027-01-01

Author asked for Lean, a reference, or a 2D reduction Kurlin solved. Found: Kurlin 2022 (2D lattices, FoCM, doi:10.1007/s10208-022-09601-8), Bright, Cooper & Kurlin 2023 (doi:10.1107/S2053273322010075), Mighell 2003 (IT conventional monoclinic cell: a, c the shortest net translations, C or I), Grimmer 1975. Correction recorded in theory_mc_it_rule.md: the proof covers the C 1 2 1 cell-choice-1 rule, not the IT conventional (C or I) rule, under which a C/I switch at a symmetry-neutral wall looks possible.

## Rule for mC, 2027-01-01

Author: use 1, the standard setting C 1 2 1, cell choice 1. Recorded in theory_mc_it_rule.md (with the metric tie-break flagged as our convention, to state in Methods), the theory note, and outline v5 (new Methods item 2, Conventions).

## No coined terms, 2027-01-01

Author: we are not going to coin terms. "Blind", "raising", "gauge", "surviving", "supersort" replaced by plain descriptions in outline v5 and the Delone graph figure (title, legend). Working notes and exhibit write-ups still use the old words; they are not draft text.

## Boundary defined, 2027-01-01

Author: make sure boundary is defined. Background item 5 in outline v5: the wall of the Selling-reduced region where one class of Selling parameters is zero; reduced cell changes across it; symmetry on it compared with either side.

## Round: outline v6 (2027-01-01)

- The post-assignment result moves out of the introduction into Results as C6, with its evidence per Bravais type (mC proof to check, oI proof to write, aP exception).
- Equal-length links defined in Background (item 7) as a relation that is not a boundary.
- Conventions in Methods cite International Tables Vol. A, Mighell 2003 and Grimmer 1975; the tie-break is stated as this paper's convention.
- Kurlin 2022 and Bright, Cooper & Kurlin 2023 cited with the mC proof in the appendix.
- Numbering: fixed list is C7, census C8.
- Wording fixes in v6: "the tie rule" replaced by a plain statement of when ties count; C4's "face bound" and "fats" replaced by a per-boundary upper bound and a description of the extreme cells; the baseline remark moved from C5 to Discussion item 2, since Results hold guarantees and comparisons with other methods are context.

## Round: to-do items worked (2027-01-01)

- Figure 1 rebuilt from the 2IVU serial simulation.
- C8 census run on all 206,214 entries as exposure; aP most exposed (1,918 of 8,522 within 1%), then mC (509 of 21,484) and oI (130 of 5,044).
- C6: oI proof written; International Tables Vol. A 2.2.16.5 checked: no rule within cell choice 1.
- C7: proof for small strain, finite-strain gap stated; numerical check found no operator outside the 6,096 set.
- C5 single-crystal check not started.
- Figures and tables placed in the outline at the items they support: Figures 1 to 6, Tables 1 to 5, one optional baseline table in Discussion; SI list expanded. Outline PDF rebuilt.

## Round: outline v7 (2027-01-02)

- Author: talk about reindexing in general; only unassigned symmetry needs care; check whether that holds, e.g. a P1 frame against a C2 target.
- Check (exhibits/mixed_p1_c2): with the frame's twofold transferred from its own metric, the map to the C2 target lies in 2/m whenever one twofold is found (one exception in 13,000 frames, at 5% strain); direct comparison of Niggli cells fails, on 2IVU in about half the frames.
- Reframing: reindexing is group cosets wherever a lattice symmetry fixes the basis (assigned or found from the metric; point group not needed). The groupoid covers triclinic lattices, cells kept in reduced form, and cells whose symmetry the tolerance misses.
- Introduction rewritten in five steps; Methods gains the transfer step; C6 widened to symmetry fixed on either side, with the P1-against-C2 test as evidence; C8 wording follows.
