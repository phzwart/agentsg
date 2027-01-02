"""The C4 sweep on real extreme cells: beta-prime fats (orthorhombic, Iba2) silver behenate,
and three plates (beta-CuPc, coronene, hexabenzocoronene).

beta'-CLC: 57.368, 22.783, 5.6945 A; beta'-MPM: 76.21, 22.63, 5.673 A
(van Langevelde et al. 2000, Acta Cryst. B56, 1103; doi:10.1107/S0108768100009927).
Iba2 is body-centred, so the primitive reduced cell is used. Same tools and
random stream as c4_band_sweep.py; no search-range limit: every lattice vector of
admissible length is a candidate column (Rayleigh-quotient bound).
"""
import itertools
import pathlib
import numpy as np

src = (pathlib.Path(__file__).parent / "c4_band_sweep.py").read_text()
exec(src[: src.index("lattices = {")])  # tools only

def short_vectors(G, lo, hi):
    """All integer vectors v with lo <= v^T G v <= hi."""
    Gi = np.linalg.inv(G)
    n = [int(np.floor(np.sqrt(hi * Gi[j, j]))) for j in range(3)]
    grid = np.array(np.meshgrid(*[np.arange(-k, k + 1) for k in n], indexing="ij")).reshape(3, -1).T
    q = np.einsum("ni,ij,nj->n", grid, G, grid)
    return grid[(q >= lo) & (q <= hi)]


def within(GA, GB, cut):
    """Every unimodular R with d(R^T GA R, GB) <= cut, with no range limit.

    The price removes the best scale; for unimodular R the mean log eigenvalue is
    m = log(det GA / det GB) / 3, and every log eigenvalue lies within
    cut * sqrt(2/3) of m. By the Rayleigh quotient, column i of R then has
    squared length in GA between (GB)_ii exp(m - w) and (GB)_ii exp(m + w).
    """
    m = np.log(np.linalg.det(GA) / np.linalg.det(GB)) / 3
    w = cut * np.sqrt(2 / 3) + 1e-9
    S = [short_vectors(GA, GB[i, i] * np.exp(m - w), GB[i, i] * np.exp(m + w)) for i in range(3)]
    out = []
    for u in S[0]:
        for v in S[1]:
            R = np.stack([np.broadcast_to(u, S[2].shape), np.broadcast_to(v, S[2].shape), S[2]], axis=2)
            R = R[np.abs(np.rint(np.linalg.det(R.astype(float)))) == 1]
            if len(R):
                out.append(R[prices(R, GA, GB) <= cut])
    return np.concatenate(out) if out else np.zeros((0, 3, 3), int)


body = [(0.5, 0.5, 0.5)]
fats = {
    "beta'-CLC (oI 57.4 22.8 5.69)": centred(cart(57.368, 22.783, 5.6945, 90, 90, 90), body),
    "beta'-MPM (oI 76.2 22.6 5.67)": centred(cart(76.21, 22.63, 5.673, 90, 90, 90), body),
    "same, as if primitive (oP 76.2 22.6 5.67)": cart(76.21, 22.63, 5.673, 90, 90, 90),
    # silver behenate, SAXS calibrant: Blanton et al. 2011, Powder Diffr. 26, 313 (COD 1507774)
    "silver behenate (aP 4.18 4.72 58.34, 89.44 89.63 75.85)": cart(4.1769, 4.7218, 58.3385, 89.440, 89.634, 75.854),
    # plates: one short stacking axis, two long axes
    # beta-Cu phthalocyanine, P21/a: Brown 1968, J. Chem. Soc. A, 2488
    "beta-CuPc (mP 19.41 4.79 14.63, b120.93)": cart(19.407, 4.790, 14.628, 90, 120.93, 90),
    # gamma-coronene, P21/a: Fawcett & Trotter (COD 5000186)
    "coronene (mP 16.11 4.70 10.10, b110.9)": cart(16.11, 4.702, 10.102, 90, 110.9, 90),
    # hexa-peri-hexabenzocoronene, C2/c: Kuebel et al. 2000, J. Mater. Chem. 10, 879 (COD 7203949)
    "HBC (mC 45.38 5.18 18.27, b106.29)": centred(cart(45.381, 5.1771, 18.266, 90, 106.293, 90), [(0.5, 0.5, 0)]),
}

for name, B in fats.items():
    B = selling_reduce(B.copy())
    G0 = B.T @ B
    a, b, c = np.sqrt(np.diag(G0))
    print(f"\n{name}: reduced primitive edges {a:.2f} {b:.2f} {c:.2f} A")
    for deg, delta in BANDS.items():
        line = []
        for p in MAGS:
            counts, flags, agree = [], 0, 0
            for s in range(SEEDS if p > 0 else 1):
                GA, GB = perturb(G0, p), perturb(G0, p)
                truth = within(GA, GB, delta)
                counts.append(len(truth))
                if len(truth):
                    flags = max(flags, int(np.abs(truth).max()))
                    d = prices(truth, GA, GB)
                    P0, p0 = truth[np.argmin(d)], d.min()
                    loops = within(GA, GA, delta + p0)
                    cand = np.einsum("nij,jk->nik", loops, P0)
                    cand = cand[prices(cand, GA, GB) <= delta]
                    agree += set(map(bytes, cand.astype(np.int8))) == set(map(bytes, truth.astype(np.int8)))
                else:
                    agree += 1
            rng_txt = f"{min(counts)}" if min(counts) == max(counts) else f"{min(counts)}-{max(counts)}"
            line.append(f"p={100 * p:.1f}%: {rng_txt}" + (f" [max entry {flags}]" if flags > 1 else "") + ("" if agree == len(counts) else " (procedure differs)"))
        print(f"  {deg:.0f} deg ({100 * delta:.1f}%): " + "; ".join(line))
print("\nNo range limit: candidates come from every lattice vector of admissible length. [max entry k] marks lists with operators whose entries reach k.")
