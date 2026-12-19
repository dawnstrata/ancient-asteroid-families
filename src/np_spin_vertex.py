"""Spin-step vertex of the Nysa-Polana complex members (census FIN 1005), split by albedo:
dark (pV < 0.12; Polana/Eulalia) vs bright (Nysa).  Checks whether the dark non-family step at
~2.36 au (Delbo) could be the dark Nysa-Polana halo.  Output: results/delbo/np_spin_vertex.txt"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS, spin_scan as SS
ROOT = Path(__file__).resolve().parents[1]
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "D", "pV", "number", "fin"])
m = m.merge(DS.load_spins(), on="number"); m = m[(np.abs(m.beta) >= 15) & (m.fin == 1005) & m.D.notna()]
grid = np.arange(2.25, 2.5001, 0.002); rng = np.random.default_rng(3); out = []
def fit(a, D, r):
    S = SS.stat_maps(a, D, r[:, None], grid)[:, :, 0]; i, k = np.unravel_index(np.argmax(S), S.shape); return grid[i], SS.KG[k], S[i, k]
for lab, g in [("dark (pV<0.12)", m[m.pV < 0.12]), ("bright (pV>=0.12)", m[m.pV >= 0.12]), ("all", m)]:
    a, D, r = g.a.values, g.D.values, (g.beta.values < 0).astype(float)
    ac, K, S = fit(a, D, r)
    bs = [fit(a[j], D[j], r[j])[0] for j in (rng.integers(0, len(g), len(g)) for _ in range(200))]
    l = f"Nysa-Polana {lab:18s} n={len(g):4d} step {ac:.3f} (bootstrap 68% {np.quantile(bs,.16):.3f}-{np.quantile(bs,.84):.3f}) S={S:.1f}"
    print(l); out.append(l)
    for a0, a1 in [(2.25, 2.33), (2.33, 2.366), (2.366, 2.40), (2.40, 2.44), (2.44, 2.50)]:
        w = (g.a >= a0) & (g.a < a1); l = f"     {a0}-{a1}: retro {DS.frac(g.beta[w] < 0)}"; print(l); out.append(l)
(ROOT / "results" / "delbo" / "np_spin_vertex.txt").write_text("\n".join(out) + "\n")
