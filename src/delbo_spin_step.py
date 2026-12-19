"""Delbo test 1b (EXPLORATORY, after seeing test 1): where is the retrograde->prograde step?
Delbo's family predicts a step at a_c = 2.366; leftover Polana (2.42) / Eulalia (2.49) halos predict
steps at their own vertices.  Sample: non-family dark bodies, 2.15<a<2.55, sin i<0.3, 3<D<=50,
|beta|>=15, inside a K=1.69 V of the trial vertex (|a-a_c| D <= K).
Step model: P(retro) = p1 for a<a_c, p2 for a>a_c; profile likelihood over a_c (with p1,p2 free),
compared with the same for bright bodies and with 1000 permutations of beta signs (look-elsewhere).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS
ROOT = DS.ROOT
sp = DS.load_spins()
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV", "number", "fin"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
m["kv_fin"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
m = m.merge(sp, on="number")
m = m[(np.abs(m.beta) >= 15) & (m.a > 2.15) & (m.a < 2.55) & (m.sini < 0.3) & (m.D > 3) & (m.D <= 50) & (m.kv_fin == 0)]
dark = m[(m.pV < 0.12) & (m.cls != "Sd")]; bright = m[m.pV >= 0.12]
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s); out.append(s)
P("non-family dark bodies with spins, retrograde fraction by a (all D):")
for lo, hi in [(2.15, 2.25), (2.25, 2.31), (2.31, 2.366), (2.366, 2.40), (2.40, 2.42), (2.42, 2.45), (2.45, 2.49), (2.49, 2.55)]:
    w = (dark.a >= lo) & (dark.a < hi); wb = (bright.a >= lo) & (bright.a < hi)
    P(f"  {lo:.3f}-{hi:.3f}: dark {DS.frac(dark.retro[w] if 'retro' in dark else dark.beta[w] < 0)}   bright {DS.frac(bright.beta[wb] < 0)}")
GRID = np.arange(2.20, 2.521, 0.002)
def ll(r, a, D, ac, K=1.69):
    v = np.abs(a - ac) * D <= K
    L = 0.0; n = 0
    for side in (a < ac, a > ac):
        x = r[v & side]
        if len(x) == 0:
            continue
        p = np.clip(x.mean(), 1e-3, 1 - 1e-3)
        L += x.sum() * np.log(p) + (len(x) - x.sum()) * np.log(1 - p); n += len(x)
    p0 = np.clip(r[v].mean(), 1e-3, 1 - 1e-3) if v.any() else 0.5
    L0 = r[v].sum() * np.log(p0) + (v.sum() - r[v].sum()) * np.log(1 - p0) if v.any() else 0
    # signed: only count steps in the Yarkovsky sense (retro inside, pro outside)
    sgn = 1 if (r[v & (a < ac)].mean() if (v & (a < ac)).any() else 0) > (r[v & (a > ac)].mean() if (v & (a > ac)).any() else 1) else -1
    return sgn * (L - L0)
for name, S in [("dark", dark), ("bright", bright)]:
    r = (S.beta.values < 0).astype(float); a = S.a.values; D = S.D.values
    prof = np.array([ll(r, a, D, x) for x in GRID])
    k = np.argmax(prof)
    rng = np.random.default_rng(1)
    null = [max(ll(rp, a, D, x) for x in GRID[::3]) for rp in (rng.permutation(r) for _ in range(300))]
    P(f"{name}: N={len(S)}  best step a_c = {GRID[k]:.3f}  dlnL = {prof[k]:.2f}  "
      f"dlnL at 2.366 = {prof[np.argmin(np.abs(GRID-2.366))]:.2f}  at 2.42 = {prof[np.argmin(np.abs(GRID-2.42))]:.2f}  "
      f"at 2.49 = {prof[np.argmin(np.abs(GRID-2.49))]:.2f};  global p (sign-permutation, 300) = {np.mean(np.array(null) >= prof[k]):.3f}")
    top = np.argsort(prof)[::-1]
    P(f"   1-dlnL interval of a_c: {GRID[prof >= prof[k]-1].min():.3f}-{GRID[prof >= prof[k]-1].max():.3f}")
(ROOT / "results" / "delbo" / "spin_step.txt").write_text("\n".join(out) + "\n")
