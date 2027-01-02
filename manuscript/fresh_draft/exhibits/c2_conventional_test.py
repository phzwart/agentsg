"""Test of the theory: a blind-face flip is invisible in the symmetry-adapted (C2) cell
exactly when, carried to that cell, it lies in the crystal's point group.

For every cross-face pair in c2_other_side_deposits.csv (A, B of one form, reduced cells
on opposite sides of a blind face), take the cheapest operator R between the reduced
cells that carries B's twofold onto A's, and its conventional form
T = C M_A R M_B^-1 C^-1. Prediction: T is in 2/m ({I, -I, 2_b, m_b}) for every pair
whose flip is a relabelling of the primitive cell only; T outside 2/m marks a face that
survives in the conventional setting (a change of monoclinic cell choice).
"""
import contextlib, csv, io, pathlib, collections
import numpy as np, duckdb

here = pathlib.Path(__file__).parent
_g = {"__file__": str(here / "delone_graph.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
globals().update({k: v for k, v in _g.items() if not k.startswith("__")})
C = np.array([[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]])
W2 = np.diag([-1.0, 1.0, -1.0])
H = [np.eye(3), -np.eye(3), W2, -W2]

con = duckdb.connect(str(here.parents[2] / "data" / "pdb_cells.duckdb"), read_only=True)
cells = {r[0]: r[1:] for r in con.execute("select pdb_id,a,b,c,alpha,beta,gamma from cells where sg_number=5").fetchall()}


def frame(cell):
    P = cart(*cell) @ C
    Bred = selling_reduce(P.copy())
    return np.rint(np.linalg.solve(P, Bred)), Bred.T @ Bred


pairs = set()
for r in csv.DictReader(open(here / "c2_other_side_deposits.csv")):
    for b in r["other_side_examples"].split():
        pairs.add((r["pdb_id"], b))
res = collections.Counter(); examples = collections.defaultdict(list)
for a, b in sorted(pairs):
    MA, NA = frame(cells[a]); MB, NB = frame(cells[b])
    ops = within(NA, NB, 0.03)
    ops = ops[np.argsort(prices(ops, NA, NB))]
    T = None
    for R in ops:
        Tc = C @ MA @ R @ np.linalg.inv(MB) @ np.linalg.inv(C)
        if np.allclose(Tc @ W2 @ np.linalg.inv(Tc), W2, atol=1e-9):
            T = Tc; break
    if T is None:
        res["no operator keeps the twofold"] += 1; examples["no operator keeps the twofold"].append((a, b)); continue
    key = "in 2/m (identity up to symmetry)" if any(np.allclose(T, h) for h in H) else "outside 2/m (survives in C2 cell)"
    res[key] += 1
    if len(examples[key]) < 8:
        examples[key].append((a, b, np.round(T, 3).tolist()))
print(f"cross-face pairs tested: {len(pairs)}")
for k, v in res.items():
    print(f"  {k}: {v}")
    for e in examples[k][:5]:
        print("     ", e)
