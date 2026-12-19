"""Follow-up of stage-B feature outer 3.117 au (C/dark, low-i slab, K = 1.18, left leg, implied 3.4 Gyr).

PRE-REGISTERED (2026-12-19, before running).  The leading mundane hypothesis is H_T: the feature is
the outer HALO of the Themis family (a_c 3.139, C-type, ~3.5 Gyr, sin i ~0.02).  Halo bodies are
outside Themis's envelope (V cut + 3-sigma e/sin i ellipse) so stage B kept them.  The alternative H_new:
an independent, older family.
Sample: outer region 2.96 < a < 3.30, sin i < 0.20, dark (pV < 0.12, class != Sd), 5.1 < D <= 50 km
(stage-B D_min), kv_fin == 0 (non-family).  LEG = inside the candidate V on the inward side:
a < 3.117 and |a - 3.117| D <= 1.18.  CTRL = same sample outside the V (u > 1.18) at 2.98 < a < 3.10.
Tests:
 T1 orbits: (e, sin i) of LEG vs CTRL vs Themis members (fin 3002).  H_T predicts LEG closer to Themis's
    (e0, s0) = (0.149, 0.023) than CTRL is; measured by the Mahalanobis distance in Themis's own spread
    scaled x3 (halo).  Fraction within 3x the Themis ellipse: LEG vs CTRL, Fisher test.
 T2 vertex: re-fit the V vertex with LEG-like bodies restricted to the Themis-like (e, sin i) box vs
    outside it.  H_T: the Themis-like ones carry the signal.  (binomial border z at fixed K = 1.18, a_c
    scanned 3.08-3.17, per subset)
 T3 spins: LEG retrograde fraction (Yarkovsky origin check; does not separate H_T and H_new).
 T4 spectra: Gaia slope/band1 of LEG vs Themis members vs CTRL (KS).
Output: results/followup_3117.txt
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs, delbo_spin as DS
ROOT = Path(__file__).resolve().parents[1]
AC, K = 3.117, 1.1842
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s); out.append(s)

m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "e", "sini", "D", "pV", "H", "number", "fin"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
g = pd.read_parquet(ROOT / "data" / "gaia_params.parquet")[["number", "slope", "band1", "snr"]]
m = m.merge(g, on="number", how="left")
dark = m[(m.a > 2.96) & (m.a < 3.30) & (m.sini < 0.20) & (m.pV < 0.12) & (m.cls != "Sd") & (m.D > 5.1) & (m.D <= 50)].copy()
dark["u"] = np.abs(dark.a - AC) * dark.D
nf = dark[dark.kv == 0]
LEG = nf[(nf.a < AC) & (nf.u <= K)]
CTRL = nf[(nf.u > K) & (nf.a > 2.98) & (nf.a < 3.10)]
TH = dark[dark.fin == 3002]
P(f"N: non-family dark {len(nf)}, LEG {len(LEG)}, CTRL {len(CTRL)}, Themis members (dark, D>5.1) {len(TH)}")

# T1
e0, s0 = TH.e.median(), TH.sini.median(); se, ss = TH.e.std(), TH.sini.std()
d = lambda x: np.hypot((x.e - e0) / se, (x.sini - s0) / ss)
for nm, x in [("LEG", LEG), ("CTRL", CTRL), ("THEMIS", TH)]:
    P(f"T1 {nm:6s} median e {x.e.median():.3f} sin i {x.sini.median():.3f}; Themis-distance median {d(x).median():.2f}; "
      f"frac within 3 Themis sigma {np.mean(d(x) <= 3):.2f}")
a1, b1 = int((d(LEG) <= 3).sum()), int((d(LEG) > 3).sum()); a2, b2 = int((d(CTRL) <= 3).sum()), int((d(CTRL) > 3).sum())
P(f"T1 Fisher (LEG more Themis-like than CTRL) p = {stats.fisher_exact([[a1, b1], [a2, b2]], 'greater')[1]:.3g};  "
  f"KS Themis-distance LEG vs CTRL p = {stats.ks_2samp(d(LEG), d(CTRL)).pvalue:.3g}")

# T2
grid = np.arange(3.08, 3.171, 0.002)
for nm, sub in [("Themis-like (<=3 sigma)", nf[d(nf) <= 3]), ("not Themis-like (>3 sigma)", nf[d(nf) > 3])]:
    r = vs.scan(sub.a.values, sub.D.values, grid, np.array([K]), side="left", mode="frac", w=0.4, da_max=0.4, nmin=10)
    z = r["z"][:, 0]
    k = np.nanargmax(z) if np.isfinite(z).any() else 0
    P(f"T2 {nm:26s} N={len(sub):5d}  z at 3.117 = {z[np.argmin(np.abs(grid - AC))]:.2f}; best a_c = {grid[k]:.3f} (z {np.nanmax(z):.2f}); "
      f"z at Themis 3.139 = {z[np.argmin(np.abs(grid - 3.139))]:.2f}")

# T3
sp = DS.load_spins()
for nm, x in [("LEG", LEG), ("CTRL", CTRL), ("THEMIS a<a_c", TH[TH.a < 3.139]), ("THEMIS a>a_c", TH[TH.a > 3.139])]:
    y = x.merge(sp, on="number"); y = y[np.abs(y.beta) >= 15]
    P(f"T3 {nm:13s} retrograde {DS.frac(y.beta < 0)}")

# T4
for nm, x in [("LEG", LEG), ("CTRL", CTRL), ("THEMIS", TH)]:
    x = x[x.snr > 15]
    l = f"T4 {nm:6s} n={len(x):4d} slope median {x.slope.median():+.3f} band1 {x.band1.median():+.3f}"
    if nm != "LEG":
        L = LEG[LEG.snr > 15]
        l += f"  KS vs LEG slope p={stats.ks_2samp(L.slope, x.slope).pvalue:.3g} band1 p={stats.ks_2samp(L.band1.dropna(), x.band1.dropna()).pvalue:.3g}"
    P(l)
(ROOT / "results" / "followup_3117.txt").write_text("\n".join(out) + "\n")

# ---------------- EXPLORATORY (added after seeing T1: LEG e/sin i sit near Hygiea's) ----------------
P("\nEXPLORATORY: Hygiea (fin 3001, a_c 3.154, CB) as the halo source")
HY = dark[dark.fin == 3001]
e1, s1 = HY.e.median(), HY.sini.median(); se1, ss1 = HY.e.std(), HY.sini.std()
dh = lambda x: np.hypot((x.e - e1) / se1, (x.sini - s1) / ss1)
for nm, x in [("LEG", LEG), ("CTRL", CTRL), ("HYGIEA", HY), ("THEMIS", TH)]:
    P(f"X1 {nm:6s} Hygiea-distance median {dh(x).median():.2f}; frac within 3 Hygiea sigma {np.mean(dh(x) <= 3):.2f}")
for nm, sub in [("Hygiea-like (<=3 sigma)", nf[dh(nf) <= 3]), ("not Hygiea-like (>3 sigma)", nf[dh(nf) > 3])]:
    r = vs.scan(sub.a.values, sub.D.values, grid, np.array([K]), side="left", mode="frac", w=0.4, da_max=0.4, nmin=10)
    z = r["z"][:, 0]
    P(f"X2 {nm:26s} N={len(sub):5d}  z at 3.117 = {z[np.argmin(np.abs(grid - AC))]:.2f}; best a_c = {grid[np.nanargmax(z)]:.3f} "
      f"(z {np.nanmax(z):.2f}); z at Hygiea 3.154 = {z[np.argmin(np.abs(grid - 3.154))]:.2f}")
x = HY[HY.snr > 15]; L = LEG[LEG.snr > 15]
P(f"X3 HYGIEA spectra n={len(x)} slope {x.slope.median():+.3f} band1 {x.band1.median():+.3f}  KS vs LEG slope p={stats.ks_2samp(L.slope, x.slope).pvalue:.3g} "
  f"band1 p={stats.ks_2samp(L.band1.dropna(), x.band1.dropna()).pvalue:.3g}")
Lh = L[dh(L) <= 3]
P(f"X3 LEG Hygiea-like subset n={len(Lh)} slope {Lh.slope.median():+.3f} band1 {Lh.band1.median():+.3f}  KS vs Hygiea slope p={stats.ks_2samp(Lh.slope, x.slope).pvalue:.3g}")
(ROOT / "results" / "followup_3117.txt").write_text("\n".join(out) + "\n")

# ---------------- EXPLORATORY: spin-step location (as src/delbo_spin_step.py) ----------------
P("\nEXPLORATORY: spin-sense step location, non-family dark bodies, outer low-i, K = 1.18")
S = nf.merge(sp, on="number"); S = S[np.abs(S.beta) >= 15]
r = (S.beta.values < 0).astype(float); aa, DD = S.a.values, S.D.values
G2 = np.arange(3.00, 3.2501, 0.002)
def ll(r, ac):
    v = np.abs(aa - ac) * DD <= K; L = 0.0
    for side in (aa < ac, aa > ac):
        x = r[v & side]
        if len(x):
            p = np.clip(x.mean(), 1e-3, 1 - 1e-3); L += x.sum() * np.log(p) + (len(x) - x.sum()) * np.log(1 - p)
    p0 = np.clip(r[v].mean(), 1e-3, 1 - 1e-3); L0 = r[v].sum() * np.log(p0) + (v.sum() - r[v].sum()) * np.log(1 - p0)
    lo, hi = r[v & (aa < ac)], r[v & (aa > ac)]
    return (L - L0) * (1 if (len(lo) and len(hi) and lo.mean() > hi.mean()) else -1)
prof = np.array([ll(r, x) for x in G2]); k = np.argmax(prof)
rng = np.random.default_rng(7)
null = [max(ll(rp, x) for x in G2[::3]) for rp in (rng.permutation(r) for _ in range(300))]
P(f"N spins {len(S)}; best step a_c = {G2[k]:.3f}, dlnL {prof[k]:.2f}, 1-dlnL range {G2[prof >= prof[k]-1].min():.3f}-{G2[prof >= prof[k]-1].max():.3f}; "
  f"dlnL at 3.117 {prof[np.argmin(np.abs(G2-3.117))]:.2f}, Themis 3.139 {prof[np.argmin(np.abs(G2-3.139))]:.2f}, Hygiea 3.154 {prof[np.argmin(np.abs(G2-3.154))]:.2f}; "
  f"global p (300 sign permutations) {np.mean(np.array(null) >= prof[k]):.3f}")
for a0, a1 in [(2.96, 3.03), (3.03, 3.08), (3.08, 3.117), (3.117, 3.14), (3.14, 3.17), (3.17, 3.22), (3.22, 3.30)]:
    w = (S.a >= a0) & (S.a < a1); P(f"   {a0:.3f}-{a1:.3f}: retrograde {DS.frac(S.beta[w] < 0)}")
(ROOT / "results" / "followup_3117.txt").write_text("\n".join(out) + "\n")

# ---------------- EXPLORATORY: same spin-step fit on Themis's own members (calibrates vertex offset) ----------------
TS = TH.merge(sp, on="number"); TS = TS[np.abs(TS.beta) >= 15]
r, aa, DD = (TS.beta.values < 0).astype(float), TS.a.values, TS.D.values
prof_t = np.array([ll(r, x) for x in G2]); kt = np.argmax(prof_t)
# bootstrap the two step locations
bs_h, bs_t = [], []
rr_h = (S.beta.values < 0).astype(float); ah, Dh = S.a.values, S.D.values
for _ in range(200):
    i = rng.integers(0, len(S), len(S)); r, aa, DD = rr_h[i], ah[i], Dh[i]
    bs_h.append(G2[np.argmax([ll(r, x) for x in G2[::2]]) * 2])
    j = rng.integers(0, len(TS), len(TS)); r, aa, DD = (TS.beta.values[j] < 0).astype(float), TS.a.values[j], TS.D.values[j]
    bs_t.append(G2[np.argmax([ll(r, x) for x in G2[::2]]) * 2])
bs_h, bs_t = np.array(bs_h), np.array(bs_t)
P(f"Themis members (N spins {len(TS)}): best step {G2[kt]:.3f} (dlnL {prof_t[kt]:.1f}); bootstrap 68%: "
  f"Themis {np.quantile(bs_t,.16):.3f}-{np.quantile(bs_t,.84):.3f}, non-family halo {np.quantile(bs_h,.16):.3f}-{np.quantile(bs_h,.84):.3f}; "
  f"P(halo step < Themis step) = {np.mean(bs_h < bs_t):.2f}; median difference {np.median(bs_t - bs_h):.3f} au")
(ROOT / "results" / "followup_3117.txt").write_text("\n".join(out) + "\n")
