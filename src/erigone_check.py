"""Is the dark inner spin step at ~2.36 Erigone's halo rather than Delbo's family?  (exploratory, 2026-12-21)
Erigone (young dark family) has its envelope vertex at 2.369 and K ~ 0.09 au km (pV 0.06); Delbo's V has
K = 1.69.  A halo of a ~0.2-0.3 Gyr family cannot spread far beyond its envelope, so: is the retrograde
excess still there for bodies far outside Erigone's V (u = (2.366 - a) D >> 0.09)?"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent)); import delbo_spin as DS, vshape as vs
ROOT = Path(__file__).resolve().parents[1]
env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv").set_index("name")
Ke = vs.C_to_K(env.loc["Erigone", "Cenv"], 0.06); P = []
P.append(f"Erigone envelope: a_c {env.loc['Erigone', 'ac']:.3f}, K = {Ke:.3f} au km (pV 0.06); Delbo K = 1.69")
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV", "number"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
m = m.merge(DS.load_spins(), on="number"); m = m[(np.abs(m.beta) >= 15) & (m.kv == 0) & (m.sini < 0.30) & m.D.notna()]
dk = m[(m.pV < 0.12) & (m.cls != "Sd") & (m.a > 2.15)]
u = (2.366 - dk.a) * dk.D
for lo, hi in [(0, 3 * Ke), (3 * Ke, 0.6), (0.6, 1.0), (1.0, 1.69), (1.69, 3.0)]:
    w = (dk.a < 2.366) & (u > lo) & (u <= hi)
    k = int((dk.beta[w] < 0).sum()); n = int(w.sum())
    P.append(f"   inward leg u in ({lo:.2f}, {hi:.2f}] = ({lo / Ke:4.0f}-{hi / Ke:4.0f}) x K_Erigone: retro {DS.frac(dk.beta[w] < 0)}  binomial p(>0.5) {stats.binomtest(k, n, 0.5, 'greater').pvalue if n else np.nan:.3g}")
w = (dk.a < 2.366) & (u > 3 * Ke) & (u <= 1.69)
P.append(f"   ALL of the leg beyond 3 x K_Erigone (u in ({3 * Ke:.2f}, 1.69]): retro {DS.frac(dk.beta[w] < 0)}, "
         f"p = {stats.binomtest(int((dk.beta[w] < 0).sum()), int(w.sum()), 0.5, 'greater').pvalue:.3g}")
print("\n".join(P)); (ROOT / "results" / "delbo" / "erigone_check.txt").write_text("\n".join(P) + "\n")
