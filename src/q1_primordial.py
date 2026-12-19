"""Q1 (born big vs born small): an upper limit on the PRIMORDIAL (non-family) fraction vs diameter,
per composition class and region.

Why not the plan's raw "planetesimal fraction" (share of bodies outside every V)?  A wide V absorbs
almost every small body near it, so a low raw fraction is partly geometry.  Instead:
  A(D)  = acceptance: the fraction of a uniform-in-a primordial background that would land OUTSIDE every
          known-family envelope (same flag() as stage B, i.e. V in (a, H) AND the 3-sigma (e, sin i) cloud).
          Monte Carlo: a uniform in the region; (e, sin i) and pV resampled from the class-region bodies
          with D > 50 km (variant: from non-family bodies of D 20-50 km); D log-uniform in the bin.
  N_out = observed bodies outside every envelope; N_tot = all bodies of the class-region-bin.
  f_prim <= UL90(N_out) / (A * N_tot)
This is CONSERVATIVE: every non-family body is treated as primordial, although many are fragments of
undetected (ghost) families or halos (e.g. Themis's, see LOG).  Born-small (all small bodies primordial)
predicts f_prim ~ 1 at every D; born-big predicts f_prim -> 0 below ~35 km and -> 1 near 100 km.
Variant 'with Delbo': inner dark bodies (sin i < 0.3, D <= 50) inside Delbo's V also count as family.
PRE-REGISTERED 2026-12-19 (before running).  Sample: 2.15 < a < 3.30, sin i < 0.35, WISE D and pV.
D bins (km): 5-10 (complete only for bright/small-H; flagged), 10-15, 15-20, 20-35, 35-50, 50-100, >100.
Output: results/q1_primordial.csv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
from families import flag

ROOT = Path(__file__).resolve().parents[1]
REG = {"inner": (2.15, 2.50), "middle": (2.50, 2.82), "pristine": (2.82, 2.96), "outer": (2.96, 3.30)}
BINS = [5, 10, 15, 20, 35, 50, 100, 1000]
NMC = 20000
rng = np.random.default_rng(1)
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "e", "sini", "H", "D", "pV"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
m = m[m.D.notna() & m.pV.notna() & (m.sini < 0.35) & (m.a > 2.15) & (m.a < 3.30)]
env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv")
CLS = {"dark": lambda d: (d.pV < 0.12) & (d.cls != "Sd"), "bright": lambda d: d.pV >= 0.12,
       "C": lambda d: d.cls == "C", "S": lambda d: d.cls == "S", "X": lambda d: d.cls == "X"}
ul90 = lambda n: stats.chi2.ppf(0.90, 2 * (n + 1)) / 2
inDelbo = lambda a, D, s: (a < 2.50) & (s < 0.30) & (np.abs(a - 2.366) * D <= 1.69) & (D <= 50)

rows = []
for cn, cf in CLS.items():
    for rn, (a0, a1) in REG.items():
        s = m[cf(m) & (m.a > a0) & (m.a < a1)]
        big = s[s.D > 50]; mid = s[(s.D > 20) & (s.D <= 50) & (s.kv == 0)]
        for D0, D1 in zip(BINS[:-1], BINS[1:]):
            b = s[(s.D > D0) & (s.D <= D1)]
            if len(b) < 5:
                continue
            nout = int((b.kv == 0).sum())
            nout_d = int(((b.kv == 0) & ~((cn in ("dark", "C")) & inDelbo(b.a, b.D, b.sini))).sum())
            for src_name, src in [("bigEI", big), ("midEI", mid)]:
                if len(src) < 5:
                    continue
                k = rng.integers(0, len(src), NMC)
                D = np.exp(rng.uniform(np.log(D0), np.log(min(D1, 300)), NMC))
                pv = src.pV.values[k]
                mc = pd.DataFrame(dict(a=rng.uniform(a0, a1, NMC), e=src.e.values[k], sini=src.sini.values[k],
                                       H=5 * np.log10(1329 / (D * np.sqrt(pv)))))
                kvmc, _ = flag(mc, env)
                A = float(np.mean(kvmc == 0))
                A_d = float(np.mean((kvmc == 0) & ~((cn in ("dark", "C")) & inDelbo(mc.a.values, D, mc.sini.values))))
                rows.append(dict(cls=cn, region=rn, D0=D0, D1=D1, N_tot=len(b), N_out=nout, ei_source=src_name,
                                 acceptance=round(A, 3), f_raw=round(nout / len(b), 3),
                                 f_prim_UL90=round(ul90(nout) / (A * len(b)), 3) if A > 0 else np.nan,
                                 N_out_withDelbo=nout_d, acceptance_withDelbo=round(A_d, 3),
                                 f_prim_UL90_withDelbo=round(ul90(nout_d) / (A_d * len(b)), 3) if A_d > 0 else np.nan))
        print(cn, rn, flush=True)
T = pd.DataFrame(rows); T.to_csv(ROOT / "results" / "q1_primordial.csv", index=False)
P = T[T.ei_source == "bigEI"].pivot_table(index=["cls", "region"], columns="D0", values="f_prim_UL90")
print("\n90% upper limit on primordial fraction (e,i from D>50 bodies); columns = D bin lower edge (km)")
print(P.round(2).to_string())
print("\nacceptance A(D):"); print(T[T.ei_source == "bigEI"].pivot_table(index=["cls", "region"], columns="D0", values="acceptance").round(2).to_string())
print("\ninner dark/C with Delbo's V counted as a family:")
print(T[(T.ei_source == "bigEI") & (T.region == "inner") & T.cls.isin(["dark", "C"])][["cls", "D0", "D1", "N_tot", "N_out", "N_out_withDelbo", "acceptance_withDelbo", "f_prim_UL90", "f_prim_UL90_withDelbo"]].to_string(index=False))
