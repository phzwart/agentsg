# Other-side deposits for the C2 entries both methods miss

Script: `c2_other_side_deposits.py`; output: `c2_other_side_deposits.csv`.

## Method

- For each of the 714 entries in `figure1_candidates.csv`, find the other C2 entries of the same form: the cheapest operator between the two reduced cells costs at most 3%.
- A neighbour is on the same side if that operator is a symmetry of the entry's reduced cell. Otherwise it reduces to a different cell and is on the other side.
- Only space group 5 is searched.

## Result

- 501 of the 714 entries have another deposit of the same form.
- 191 have at least one same-form deposit on the other side, 664 cross-face pairs in all, counted from each entry.
- The largest group is a 70 × 71 × 72 Å, β ≈ 100.5° form, the form of 2C90 in Figure 1. One entry of it has 145 same-form deposits on the other side.

## Caveats

- A neighbour counts as other side whenever the cheapest operator is not a symmetry of the entry's cell. That could also come from a second face, not only the blind face found.
- The other-side deposits need not lie within half the band of the face themselves, so they need not appear in the candidate list.
