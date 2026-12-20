"""Cybele spin-sense anomaly: is it resonance-edge sorting, a dispersed family, or spin-orbit resonances?

Observation (idea 3, exploratory): non-family Cybele bodies (3.278 < a < 3.579, sin i < 0.30) are ~75%
retrograde inward of 3.40 au and ~85% prograde outward of 3.43 au.

Correction to idea 3 (before running this script): the "too wide for Yarkovsky" remark assumed
rho = 2.5 g/cc.  Cybele-zone bodies have rho ~ 1.3 g/cc, for which 4.5 Gyr of drift moves a 15 km body
~0.17 au -- more than half the 2:1-to-7:4 zone (0.30 au).  In that saturated regime pure edge sorting
(Hanus et al. 2011) leaves retrograde bodies on [a_lo, a_hi - d] and prograde on [a_lo + d, a_hi]: a sharp
step at the zone midpoint (3.43 au for 2:1-7:4).  The pre-registered edge model in edge_sorting.py used
8 K values, so its split point could only sit at ~3.39, 3.43 or 3.47 -- too coarse.

PREDICTIONS STATED BEFORE RUNNING (2026-12-20):
  H_edge  (resonance-edge sorting, saturated):
     E1  the step lies near the zone midpoint 3.43 and does not move with D for D <~ 20 km; for the
         largest bodies (d < half-zone) a mixed 50/50 band appears around the midpoint.
     E2  the fine-grid symmetric edge model (one K for both edges) fits as well as edge + family
         (parametric bootstrap p > 0.05).
     E3  the total number density of Cybele bodies (all, no spin needed) dips near the midpoint.
  H_fam   (dispersed family at a_c ~ 3.41):
     F1  edge + family beats the fine-grid edge model (p < 0.05);
     F2  the bodies near the step share a composition distinct from the zone (pV, Gaia class);
     F3  the step location is independent of D, AND the retrograde zone width shrinks as 1/D away
         from a_c (large retrograde bodies only near a_c).
  H_sor   (secular spin-orbit resonance acting on prograde rotators on one side, Durech & Hanus 2023):
     S1  the missing prograde bodies on the inward side are at low |beta| (excess |beta| < 15 inward);
     S2  the inward prograde bodies that remain have systematically lower |beta| than outward ones.
  H_sys   (pole-solution systematics): the step differs between catalogues -- already NOT seen
         (Durech-only 76/20%, DR4-only 72/10%).
Output: results/cybele_anomaly.txt
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS
import edge_sorting as ES

ROOT = Path(__file__).resolve().parents[1]
ALO, AHI = 3.278, 3.579
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s, flush=True); out.append(s)

m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "e", "sini", "H", "D", "pV", "number"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
z = m[(m.a > ALO) & (m.a < AHI) & (m.sini < 0.30)].copy()
z["Dz"] = np.where(z.D.notna(), z.D, 1329 / np.sqrt(0.06) * 10 ** (-z.H / 5))
sp = DS.load_spins()
s = z.merge(sp, on="number"); s = s[(s.kv == 0) & (s.Dz <= 100)]
s15 = s[np.abs(s.beta) >= 15]

# E3: number density (all bodies, H <= 16 complete; non-family)
P("E3 number density of non-family Cybele bodies (H <= 16), per 0.02 au:")
nf = z[(z.kv == 0) & (z.H <= 16)]
edges = np.arange(3.28, 3.58, 0.02); h = np.histogram(nf.a, edges)[0]
P("   " + "  ".join(f"{e:.2f}:{n}" for e, n in zip(edges[:-1], h)))

# step location by D bin (simple single-step MLE over a grid, no V)
def step(a, r):
    g = np.arange(3.30, 3.56, 0.002); best = (-np.inf, np.nan)
    for x in g:
        l, h_ = a < x, a >= x
        if l.sum() < 5 or h_.sum() < 5:
            continue
        L = ES.ll(r[l].sum(), l.sum()) + ES.ll(r[h_].sum(), h_.sum())
        best = max(best, (L, x))
    return best[1]

P("\nE1/F3 step location by size (|beta| >= 15; bootstrap 68%):")
rng = np.random.default_rng(1)
for d0, d1 in [(0, 10), (10, 15), (15, 25), (25, 100)]:
    g = s15[(s15.Dz >= d0) & (s15.Dz < d1)]; a, r = g.a.values, (g.beta.values < 0).astype(float)
    bs = [step(a[j], r[j]) for j in (rng.integers(0, len(g), len(g)) for _ in range(200))]
    P(f"   D {d0:3d}-{d1:3d} km  N={len(g):3d}  step {step(a, r):.3f}  ({np.nanquantile(bs, .16):.3f}-{np.nanquantile(bs, .84):.3f})"
      f"   retro a<3.39 {DS.frac(g.beta[g.a < 3.39] < 0)}  3.39-3.44 {DS.frac(g.beta[(g.a >= 3.39) & (g.a < 3.44)] < 0)}  >3.44 {DS.frac(g.beta[g.a >= 3.44] < 0)}")
P(f"   zone midpoint (2:1-7:4) = {(ALO + AHI) / 2:.3f}")

# S1/S2: |beta| distributions by side
P("\nS1/S2 pole latitude by side (all |beta|):")
for lab, w in [("inward a<3.40", s.a < 3.40), ("outward a>3.43", s.a > 3.43)]:
    g = s[w]
    P(f"   {lab:15s} N={len(g):3d}  |beta|<15: {DS.frac(np.abs(g.beta) < 15)}   median |beta| prograde {np.median(g.beta[g.beta > 15]) if (g.beta > 15).any() else np.nan:.0f}"
      f" (n={(g.beta > 15).sum()}), retrograde {np.median(-g.beta[g.beta < -15]) if (g.beta < -15).any() else np.nan:.0f} (n={(g.beta < -15).sum()})")
pi = s[(s.a < 3.40) & (s.beta > 15)].beta; po = s[(s.a > 3.43) & (s.beta > 15)].beta
if len(pi) > 2 and len(po) > 2:
    P(f"   prograde |beta| inward vs outward: Mann-Whitney p (inward lower) = {stats.mannwhitneyu(pi, po, alternative='less').pvalue:.3g}")

# F2: composition by side (all non-family bodies with WISE pV; spins not needed)
P("\nF2 composition (non-family, WISE):")
w = z[(z.kv == 0) & z.pV.notna()]
for lab, x in [("a<3.40", w[w.a < 3.40]), ("3.40-3.43", w[(w.a >= 3.40) & (w.a <= 3.43)]), ("a>3.43", w[w.a > 3.43])]:
    P(f"   {lab:10s} N={len(x):4d} median pV {x.pV.median():.3f}  Gaia classes {x.cls.value_counts(normalize=True).round(2).head(4).to_dict()}")
P(f"   KS pV inward vs outward p = {stats.ks_2samp(w.pV[w.a < 3.40], w.pV[w.a > 3.43]).pvalue:.3g}")

# E2/F1: fine-grid edge model vs edge + family, and symmetric (one K) edge model
P("\nE2/F1 fine-grid models (|beta| >= 15):")
ES.KS = np.logspace(np.log10(0.15), np.log10(8.0), 24)
a, D, r = s15.a.values, s15.Dz.values, (s15.beta.values < 0).astype(float)
EZ = ES.edge_zones(a, D, ALO, AHI)
LE = ES.fit_E(EZ, r)
sym = np.array([i * len(ES.KS) + i for i in range(len(ES.KS))]); LEs = ES.fit_E(EZ[sym], r)
KF = np.logspace(np.log10(0.15), np.log10(8.0), 10)
fam, lab = [], []
for ac in np.arange(ALO + 0.03, AHI - 0.0299, 0.006):
    for Kf in KF:
        inV = np.abs(a - ac) * D <= Kf; fam.append((inV & (a < ac), inV & (a > ac))); lab.append((ac, Kf))
LF, fi = ES.fit_EF(EZ, fam, r)
P(f"   lnL: symmetric edge {LEs:.2f} | free edge {LE:.2f} | edge + family {LF:.2f} (a_c {lab[fi][0]:.3f}, K_f {lab[fi][1]:.2f})")
best = max(range(len(EZ)), key=lambda c: sum(ES.ll(r[EZ[c] == j].sum(), (EZ[c] == j).sum()) for j in range(3)))
Kl, Kh = ES.KS[best // len(ES.KS)], ES.KS[best % len(ES.KS)]
pz = np.array([r[EZ[best] == j].mean() if (EZ[best] == j).any() else 0.5 for j in range(3)])
P(f"   best free edge: K_lo {Kl:.2f}, K_hi {Kh:.2f} au km; retro lo {pz[0]:.2f}, hi {pz[1]:.2f}, middle {pz[2]:.2f};"
  f" implied split for overlapping layers at a = {ALO + (AHI - ALO) * Kl / (Kl + Kh):.3f}")
null = []
for _ in range(100):
    rb = (rng.random(len(a)) < pz[EZ[best]]).astype(float)
    null.append(ES.fit_EF(EZ, fam, rb)[0] - ES.fit_E(EZ, rb))
P(f"   dlnL(edge+family - free edge) = {LF - LE:.2f}; parametric bootstrap p = {np.mean(np.array(null) >= LF - LE):.3f} (null 95% {np.quantile(null, .95):.2f})")
P(f"   dlnL(free edge - symmetric edge) = {LE - LEs:.2f} (1 extra parameter; chi2 p = {stats.chi2.sf(2 * (LE - LEs), 1):.3g})")

# physical scale: K for 4.5 Gyr of full-strength drift
for rho in (1.3, 2.5):
    C = 4.5e-4 * (2.5 / 3.43) ** 2 * (2.5 / rho)
    K = C * 1329 / np.sqrt(0.06)
    P(f"   physical K for 4.5 Gyr at rho {rho}: {K:.2f} au km -> drift {K / 15:.3f} au at D = 15 km (half-zone {(AHI - ALO) / 2:.3f})")
(ROOT / "results" / "cybele_anomaly.txt").write_text("\n".join(out) + "\n")
