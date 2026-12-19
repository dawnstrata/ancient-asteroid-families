"""Delbo test 4 — Gaia DR4 spectral coherence of the claimed family's inward leg.
PRE-REGISTERED (2026-12-19): sample = WISE dark (pV<0.12, class != Sd), 2.15<a<2.50, sin i<0.30,
3<D<=50, Gaia DR4 spectrum snr > 15.  Groups:
  LEG   : non-family (outside known V envelopes), a < 2.366, inside Delbo's V (|a-2.366| D <= 1.69)
  OUTW  : non-family dark bodies at a > 2.366 inside the same V (Delbo report no outward leg; background-like)
  NP    : Nysa-Polana (census FIN 1005, includes Eulalia) dark members
  ERI   : Erigone (FIN 1006) members (CX)
  LEGRET: LEG members with a retrograde spin solution (|beta|>=15)
Statistics: median slope (480-770 nm), band1, and two-sample KS (slope, band1) LEG vs each group.
Expectation if LEG is one family: a narrower slope distribution than the background (OUTW), and
distinct from NP/ERI at least in slope.  Caveat known beforehand: dark inner-belt spectra are similar
(B/C/X), so this test is weak; a null here is uninformative, a sharp difference would be informative.
Output: results/delbo/spectra.txt
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS
ROOT = DS.ROOT
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV", "number", "fin"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
m = m.merge(pd.read_parquet(ROOT / "data" / "gaia_params.parquet"), on="number")
s = m[(m.a > 2.15) & (m.a < 2.50) & (m.sini < 0.3) & (m.D > 3) & (m.D <= 50) & (m.pV < 0.12) & (m.cls != "Sd") & (m.snr > 15)].copy()
s["u"] = np.abs(s.a - 2.366) * s.D
sp = DS.load_spins(); s = s.merge(sp[["number", "beta"]], on="number", how="left")
G = {"LEG": s[(s.kv == 0) & (s.a < 2.366) & (s.u <= 1.69)],
     "OUTW": s[(s.kv == 0) & (s.a > 2.366) & (s.u <= 1.69)],
     "NP": s[s.fin == 1005], "ERI": s[s.fin == 1006]}
G["LEGRET"] = G["LEG"][G["LEG"].beta < -15]
out = []
for k, x in G.items():
    l = (f"{k:7s} n={len(x):4d}  slope median {x.slope.median():+.3f} (IQR {x.slope.quantile(.75)-x.slope.quantile(.25):.3f})"
         f"  band1 median {x.band1.median():+.3f} (IQR {x.band1.quantile(.75)-x.band1.quantile(.25):.3f})")
    if k != "LEG" and len(x) > 3 and len(G["LEG"]) > 3:
        l += (f"   KS vs LEG: slope p={stats.ks_2samp(G['LEG'].slope, x.slope).pvalue:.3g}"
              f"  band1 p={stats.ks_2samp(G['LEG'].band1.dropna(), x.band1.dropna()).pvalue:.3g}")
    print(l); out.append(l)
# dispersion test: is LEG narrower in slope than OUTW? (Levene / bootstrap of IQR)
L, O = G["LEG"].slope.values, G["OUTW"].slope.values
rng = np.random.default_rng(4)
iqr = lambda v: np.subtract(*np.quantile(v, [.75, .25]))
boot = [iqr(rng.choice(O, len(L))) for _ in range(5000)]
l = f"slope IQR LEG {iqr(L):.3f} vs OUTW draws of same n: fraction <= LEG = {np.mean(np.array(boot) <= iqr(L)):.3f}"
print(l); out.append(l)
(ROOT / "results" / "delbo" / "spectra.txt").write_text("\n".join(out) + "\n")
