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
