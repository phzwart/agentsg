"""Blind-edge examples against a bounded unimodular search, with the entry bound as a knob.

Baseline: the brute search behind Kabsch (1993) in XDS (same-volume cells from index
combinations -1, 0, +1 of a seed cell) and the cctbx unimodular search
(scitbx.math.unimodular_generator(range), used by uctbx similarity transforms).
Both enumerate integer matrices of determinant +1 with every entry bounded by a range.
cctbx is not installed here, and baselines are re-implemented from their description:
unimodular_matrices(max_entry) yields the same set as unimodular_generator(max_entry),
every 3x3 integer matrix with |entry| <= max_entry and determinant +1.

Per case (the frames of delone_edge_examples.py, plus the triclinic case):
  - truth: every operator from A's reduced cell to B's within the band (3 deg, 14.8%),
    by exact enumeration with no range limit, kept at determinant +1 (R and -R give the
    same metric, so the +1 half is one per pair);
  - recovered: true operators inside the bounded set. The acceptance test is the band
    itself, so a miss comes from the entry bound alone, never from a tolerance.
Also reported: the largest entry that any true operator needs.
"""
import contextlib
import io
import pathlib
import sys
import time
import numpy as np

here = pathlib.Path(__file__).parent
_g = {"__file__": str(here / "delone_edge_examples.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_edge_examples.py").read_text(), "edges", "exec"), _g)
cases, within, prices, DELTA, reduced = _g["cases"], _g["within"], _g["prices"], _g["DELTA"], _g["reduced"]


def unimodular_matrices(max_entry, det=1):
    """Every 3x3 integer matrix with |entry| <= max_entry and determinant det (+1 or -1).

    Rows 0 and 1 are enumerated; row 2 must satisfy row2 . (row0 x row1) = det.
    det=1 reproduces scitbx.math.unimodular_generator(range=max_entry)."""
    r = np.arange(-max_entry, max_entry + 1)
    rows = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    out = []
    for r0 in rows:
        c = np.cross(r0, rows)                      # cofactor vectors for every row 1
        dots = c @ rows.T                           # (n rows1, n rows2)
        i1, i2 = np.nonzero(dots == det)
        if len(i1):
            M = np.empty((len(i1), 3, 3), dtype=np.int64)
            M[:, 0] = r0
            M[:, 1] = rows[i1]
            M[:, 2] = rows[i2]
            out.append(M)
    return np.concatenate(out)


def bounded_search(GA, GB, cut, Ms):
    """Operators R in Ms with d(R^T GA R, GB) <= cut, R acting on columns.

    Column lengths are screened first with the Rayleigh bound used by within()."""
    m = np.log(np.linalg.det(GA) / np.linalg.det(GB)) / 3
    w = cut * np.sqrt(2 / 3) + 1e-9
    Rs = np.transpose(Ms, (0, 2, 1))                 # basis vectors as columns
    q = np.einsum("nji,jk,nki->ni", Rs, GA, Rs)      # squared column lengths in GA
    lo, hi = np.diag(GB) * np.exp(m - w), np.diag(GB) * np.exp(m + w)
    keep = np.all((q >= lo) & (q <= hi), axis=1)
    R = Rs[keep]
    return R[prices(R, GA, GB) <= cut] if len(R) else R


if __name__ == "__main__":
    ranges = [int(x) for x in sys.argv[1:]] or [1, 2, 3]
    gens = {}
    for k in ranges:
        t = time.time()
        gens[k] = unimodular_matrices(k)
        print(f"max entry {k}: {len(gens[k])} matrices of determinant +1 ({time.time() - t:.1f} s)")

    _t = {"__file__": str(here / "c5_triclinic_case.py")}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile((here / "c5_triclinic_case.py").read_text(), "tri", "exec"), _t)
    allcases = list(cases) + [("triclinic 40 50 60 (gamma 90)", "blind",
                               _t["frame"](+1, 0.01), _t["frame"](-1, 0.01))]

    print(f"\nBand {100 * DELTA:.1f}% (3 deg). Counts are operators of determinant +1.")
    head = " | ".join(f"range {k} found" for k in ranges)
    print(f"{'case':30s} {'kind':8s} {'true':>4s} {'max |entry|':>11s} | {head}")
    rows = []
    for label, kind, GA, GB in allcases:
        NA, _ = reduced(GA)
        NB, _ = reduced(GB)
        truth = [R for R in within(NA, NB, DELTA) if round(np.linalg.det(R)) == 1]
        T = {R.astype(np.int64).tobytes() for R in truth}
        need = max((int(np.abs(R).max()) for R in truth), default=0)
        found = []
        for k in ranges:
            W = {R.astype(np.int64).tobytes() for R in bounded_search(NA, NB, DELTA, gens[k])}
            found.append(len(T & W))
        rows.append((label, kind, len(T), need, found))
        print(f"{label:30s} {kind:8s} {len(T):4d} {need:11d} | " + " | ".join(f"{f:13d}" for f in found))

    print()
    for kind in ("blind", "raising"):
        sel = [r for r in rows if r[1] == kind]
        for j, k in enumerate(ranges):
            full = sum(r[4][j] == r[2] for r in sel)
            none = sum(r[4][j] == 0 and r[2] > 0 for r in sel)
            print(f"{kind:8s} range {k}: {len(sel)} cases; complete {full}, partial {len(sel) - full - none}, none {none}")
    print("largest entry needed, over all cases:", max(r[3] for r in rows))
