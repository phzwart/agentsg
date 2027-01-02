"""C7 numerical check: operators between reduced cells of two perturbed copies of one lattice
lie in the fixed set U of 6,096 matrices (agentsg.cell.strain_closure.universal_operators).

For one ideal metric per Delone sort (24), two independent random traceless strains of size p
(affine-invariant distance p from the ideal metric), each Selling-reduced from the same starting
basis; W is the integer matrix from the first reduced basis to the second. Counts W not in U,
300 pairs per sort and size. Controls: 100 pairs per sort at p = 50%; the share of random
unimodular matrices with entries up to 3 that lie in U.
Run from this folder: python c7_fixed_list_check.py
"""
import contextlib, io, runpy, sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "agentsg" / "src"))
from agentsg.cell.strain_closure import universal_operators

with contextlib.redirect_stdout(io.StringIO()):
    M = runpy.run_path(str(HERE / "census_exposure.py"), run_name="lib")
sorts, names, perturb, sred, sqrtm_spd = M["sorts"], M["names"], M["perturb"], M["selling_reduce"], M["sqrtm_spd"]
Uset = {tuple(np.asarray(u, int).ravel()) for u in universal_operators()}
rng = np.random.default_rng(20270102)


def red_op(G):
    B0 = sqrtm_spd(G)
    return np.rint(np.linalg.solve(B0, sred(B0.copy()))).astype(int)


def op(G0, p):
    return np.rint(np.linalg.solve(red_op(perturb(G0, p)), red_op(perturb(G0, p)))).astype(int)


rows = []
for key, d in sorted(sorts.items(), key=lambda kv: names[kv[0]]):
    G0 = d["G"] / np.trace(d["G"])
    for p in (0.005, 0.01, 0.02, 0.05, 0.074, 0.148):
        rows.append((names[key], p, sum(tuple(op(G0, p).ravel()) not in Uset for _ in range(300))))
R = pd.DataFrame(rows, columns=["sort", "p", "misses_of_300"]).pivot(index="sort", columns="p", values="misses_of_300")
print(R.to_string())
R.to_csv(HERE / "c7_fixed_list_check.csv")
miss = sum(tuple(op(d["G"] / np.trace(d["G"]), 0.5).ravel()) not in Uset for d in sorts.values() for _ in range(100))
print(f"p = 50%: {miss} of {100 * len(sorts)} not in U")
rnd = np.random.default_rng(1).integers(-3, 4, (200000, 3, 3))
rnd = rnd[np.abs(np.rint(np.linalg.det(rnd.astype(float)))) == 1]
print(f"random unimodular, entries up to 3: {np.mean([tuple(w.ravel()) in Uset for w in rnd]):.4f} in U (of {len(rnd)})")
