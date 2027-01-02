# Check of the claimed misses on real C2 crystals

Script: `c2_blind_face_verify.py`; outputs: `c2_blind_face_verify.csv`, `c2_blind_face_verify.txt`, and the Figure 1 list `figure1_candidates.csv`.

## Method

- Each candidate from `c2_blind_face_search.csv` is pushed across its nearest blind face: the face class of Selling parameters goes from +p to −p.
- Truth: every operator between the two reduced cells within 3°, by exact enumeration with no bound on the entries.
- The methods checked are Le Page at 3° on the first reduced cell, and agentsg's cosym-style coset method for a P1 crystal at 2%, 2° and at 5%, 5°.

## Result

- 2,104 candidates were checked. 82 were skipped because the face could not be rebuilt or no true operator was found.
- A true operator exists in all 2,104. The cheapest costs twice the face distance, as expected.
- Le Page finds none of the true operators in 2,099 of 2,104.
- The cosym method finds none in 720 (at 2%, 2°) and in 717 (at 5%, 5°). It errored on 2 cases at 5%, 5°, where agentsg's tolerance group failed to close. Its Niggli cell-choice transforms catch the rest.
- All three miss in 714 cases. Those form the Figure 1 list.
- Most of the top of that list has a ≈ b, for example 4P1Y, 4IHC, 4CPI and 2IVU.

## Skipped cases

All 82 skipped candidates sit 7.05–7.40% from the face, at the edge of the half-band cut. Mirroring doubles the distance, and slightly more than doubles it, so each pair lands just outside the 14.8% band. With no operator in the band, no method was tested on them. This is a flaw in how the test pairs were built, not a failure of any method. The fix is a smaller push across the face.

## What the reference is

The true operators come from the exact enumeration within the band, with no bound on the entries. The closure code itself has not yet been run on these crystals. The paper claims it returns exactly this list; running it side by side is the next check.

## Outcome per method

Per-case outcomes are in `c2_method_outcomes.csv`: complete, partial or none for each method, or error, or skipped with the reason.

| Method | Complete | Partial | None | Error |
| --- | --- | --- | --- | --- |
| Exact enumeration | 2,104 | 0 | 0 | 0 |
| Le Page, 3° | 0 | 5 | 2,099 | 0 |
| cosym, 2%, 2° | 1,338 | 46 | 720 | 0 |
| cosym, 5%, 5° | 1,351 | 34 | 717 | 2 |

- Complete recovery for cosym means every coset of {±I} is found, that is, half the true operators.
- Le Page counts its group's elements among the true operators. Across a blind face the two reduced cells differ, so its self-maps almost never coincide with the arrows between them.
- None of the 86 all-miss cases with a within 0.5% of b is caught by cosym in any case. Among the 1,338 cases cosym catches completely, none has a within 0.5% of b.

## Figure 1

- Script `figure1.py`, output `figure1.png`.
- Cell: 2C90 (70.30 × 71.54 × 72.35 Å, β 100.41°), the all-miss entry nearest the median face distance of that list (2.85%).
- Panel a: the reduced-cell angles jump at the face.
- Panel b: Le Page's group order stays at 4 across it.
- Panel c: only the exact enumeration returns the true operators between the two end cells.
