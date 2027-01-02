"""Blind-edge examples and the triclinic case, re-run against agentsg's own baseline.

Baseline: agentsg.cell.ambiguity.reindexing_ambiguity_operators, the package's
re-implementation of the dials.cosym coset method (Gildea & Winter 2018): coset
representatives of the crystal Laue group in the tolerance metric-automorphism
group of the reference cell, with cell-choice transforms across Niggli boundaries
included by design. Run for a P1 crystal (Laue group -1), so the candidates are
every operator the reference metric admits within tolerance: the most generous
use of the baseline. Tolerances: the package defaults (2% lengths, 2 deg angles)
and a widened setting (5%, 5 deg).

Per case: frames A and B are each Niggli-reduced (agentsg's own Niggli reduction).
Truth: every operator from A's reduced cell to B's within the band (3 deg, 14.8%),
by exact enumeration. Recovered: true operators that are among the baseline's
candidates computed on A's reduced cell.
"""
import contextlib
import io
import pathlib
import sys
import numpy as np

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here.parents[2] / "agentsg" / "src"))
from agentsg.cell.ambiguity import reindexing_ambiguity_operators
from agentsg.cell.reduction import niggli_reduce

_g = {"__file__": str(here / "delone_edge_examples.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_edge_examples.py").read_text(), "edges", "exec"), _g)
cases, within, prices, DELTA = _g["cases"], _g["within"], _g["prices"], _g["DELTA"]


def cell_of(G):
    a, b, c = np.sqrt(np.diag(G))
    al = np.degrees(np.arccos(G[1, 2] / (b * c)))
    be = np.degrees(np.arccos(G[0, 2] / (a * c)))
    ga = np.degrees(np.arccos(G[0, 1] / (a * b)))
    return (a, b, c, al, be, ga)


def metric_of(cell):
    a, b, c, al, be, ga = cell
    al, be, ga = np.radians([al, be, ga])
    return np.array([[a * a, a * b * np.cos(ga), a * c * np.cos(be)],
                     [a * b * np.cos(ga), b * b, b * c * np.cos(al)],
                     [a * c * np.cos(be), b * c * np.cos(al), c * c]])


def run(label, kind, GA, GB, tols):
    ca, _ = niggli_reduce(*cell_of(GA))
    cb, _ = niggli_reduce(*cell_of(GB))
    NA, NB = metric_of(ca), metric_of(cb)
    truth = within(NA, NB, DELTA)
    T = {R.astype(int).tobytes() for R in truth}
    out = [label, kind, len(T)]
    for lt, at in tols:
        ops = reindexing_ambiguity_operators(1, tuple(ca), length_tol_pct=lt, angle_tol_deg=at)
        W = {np.array([[int(x) for x in row] for row in op.W.rows]).tobytes() for op in ops}
        out += [len(W), len(T & W)]
    return out


tols = [(2.0, 2.0), (5.0, 5.0)]
rows = [run(l, k, GA, GB, tols) for l, k, GA, GB in cases]
# the triclinic accidental-zero case (c5_triclinic_case.py), at t = 1%
_t = {"__file__": str(here / "c5_triclinic_case.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "c5_triclinic_case.py").read_text(), "tri", "exec"), _t)
GA, GB = _t["frame"](+1, 0.01), _t["frame"](-1, 0.01)
rows.append(run("triclinic 40 50 60 (gamma 90)", "blind", GA, GB, tols))

print(f"Band {100 * DELTA:.1f}% (3 deg). Baseline: agentsg cosym-style cosets for a P1 crystal.")
print("The baseline returns one representative per coset of the Laue group -1 (W or -W),")
print("so complete recovery means found = truth / 2.")
print(f"{'case':30s} {'kind':8s} {'true cosets':>11s} | {'2%,2deg found':>13s} | {'5%,5deg found':>13s}")
for r in rows:
    print(f"{r[0]:30s} {r[1]:8s} {r[2] // 2:11d} | {r[4]:13d} | {r[6]:13d}")
for kind in ("blind", "raising"):
    sel = [r for r in rows if r[1] == kind]
    for j, name in ((4, "default 2%, 2 deg"), (6, "widened 5%, 5 deg")):
        full = sum(r[j] == r[2] // 2 for r in sel)
        none = sum(r[j] == 0 for r in sel)
        part = len(sel) - full - none
        print(f"{kind:8s} {name}: {len(sel)} cases; complete {full}, partial {part}, none {none}")
