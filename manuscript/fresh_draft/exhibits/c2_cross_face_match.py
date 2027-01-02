"""Five real cross-face pairs: reindex B onto A's cell, then an origin and symmetry match.

Pairs (A from figure1_candidates.csv, B a same-form deposit on the other side of A's
blind face, from c2_other_side_deposits.csv; each pair is the same protein):
  2C90 / 1AWF, 2IVU / 2IVV, 1GHX / 1HXE, 7LQL / 3GJD, 4I15 / 6FE3.

Per pair:
  1. reduced cells: conventional C2 basis -> primitive (C) -> Selling-reduced (M);
  2. the cheapest operator R between the reduced cells within the 3 deg band (exact
     enumeration); the reindexing in the conventional bases is T = C M_A R M_B^-1 C^-1,
     so that fractional coordinates map as x_A = T x_B. T must carry B's C 1 2 1
     operators onto A's; the cheapest R that does is used;
  3. protein atoms paired by chain permutation, residue number and atom name;
  4. agentsg.match_models on A and T x_B: origin and symmetry search under the
     Euclidean normalizer of C 1 2 1 (proper operations only);
  5. the same match with B left in its deposited setting, for comparison.
Structures are read from the mmCIF files in the folder given as the first argument.
"""
import contextlib
import io
import pathlib
import sys
from fractions import Fraction
import numpy as np
import gemmi

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here.parents[2] / "agentsg" / "src"))
from agentsg.match_models import match_models, _pair_chains

_g = {"__file__": str(here / "delone_graph.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
globals().update({k: v for k, v in _g.items() if not k.startswith("__")})
DELTA = BANDS[3.0]

PAIRS = [("2C90", "1AWF"), ("2IVU", "2IVV"), ("1GHX", "1HXE"), ("7LQL", "3GJD"), ("4I15", "6FE3")]
FOLDER = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else here.parents[3] / "pdb_structures"
C = np.array([[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]])  # primitive vectors of C-centring, as columns
W2 = np.diag([-1.0, 1.0, -1.0])                                      # the twofold along b


def reduced_frame(cell):
    conv = cart(*cell)
    P = conv @ C
    Bred = selling_reduce(P.copy())
    M = np.rint(np.linalg.solve(P, Bred))
    assert abs(abs(np.linalg.det(M)) - 1) < 1e-9
    return M, Bred.T @ Bred


def protein_atoms(st):
    rows = []
    for ch in st[0]:
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info is None or not info.is_amino_acid():
                continue
            seen = set()
            for at in res:
                if at.altloc not in ("\0", "A") or at.name in seen:
                    continue
                seen.add(at.name)
                rows.append((ch.name, res.seqid.num, (res.seqid.icode or "").strip(), at.name, [at.pos.x, at.pos.y, at.pos.z]))
    return rows


def frac(st, xyz):
    return [list(st.cell.fractionalize(gemmi.Position(*p)).tolist()) for p in xyz]


def as_fractions(T):
    return [[str(Fraction(float(x)).limit_denominator(12)) for x in row] for row in T]


print(f"{'pair':12s} {'atoms':>6s} {'T (x_A = T x_B)':34s} {'rmsd reindexed':>14s} {'rmsd deposited':>14s}  best placement (reindexed)")
for a, b in PAIRS:
    sa, sb = gemmi.read_structure(str(FOLDER / f"{a}.cif")), gemmi.read_structure(str(FOLDER / f"{b}.cif"))
    ca = (sa.cell.a, sa.cell.b, sa.cell.c, sa.cell.alpha, sa.cell.beta, sa.cell.gamma)
    cb = (sb.cell.a, sb.cell.b, sb.cell.c, sb.cell.alpha, sb.cell.beta, sb.cell.gamma)
    MA, NA = reduced_frame(ca)
    MB, NB = reduced_frame(cb)
    ops = within(NA, NB, DELTA)
    ops = ops[np.argsort(prices(ops, NA, NB))]
    T = None
    for R in ops:
        Tc = C @ MA @ R @ np.linalg.inv(MB) @ np.linalg.inv(C)
        if np.allclose(Tc @ W2 @ np.linalg.inv(Tc), W2, atol=1e-9):
            T = Tc
            R_used = R
            break
    reduced_same = np.allclose(MA, MB)
    pa, pb, chains = _pair_chains(protein_atoms(sa), protein_atoms(sb))
    fa, fb = frac(sa, pa), frac(sb, pb)
    fbT = [list(T @ np.array(x)) for x in fb]
    re = match_models(fa, fbT, 5, ca)
    dep = match_models(fa, fb, 5, ca)
    best = re.best
    place = (f"M={[[int(x) for x in r] for r in best.reindex.rows]} op={best.operator} "
             f"origin={tuple(str(x) for x in best.discrete_origin.v)} float_y={float(best.floating_shift.v[1]):+.3f}")
    print(f"{a}/{b:6s} {len(pa):6d} {str(as_fractions(T)):34s} {re.best.rmsd:14.2f} {dep.best.rmsd:14.2f}  {place}")
    print(f"{'':12s} reduced cells differ: {not reduced_same}; R = {R_used.astype(int).tolist()}; "
          f"price {100 * float(prices(R_used[None], NA, NB)[0]):.2f}%; chains {chains}")
