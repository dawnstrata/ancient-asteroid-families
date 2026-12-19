"""Idea 2 — obliquity as an age clock.

Physics: YORP drives spin axes towards extreme obliquities (near 0 or 180 deg) on a timescale
tau_YORP ∝ D^2 a^2.  So in an old family a larger share of members should have extreme poles
(|beta| large) than in a young one, at the same D.  We use the pole ecliptic latitude |beta| as a proxy
for |cos obliquity| (fine for low-i orbits; we lack osculating Omega/i).

PRE-REGISTERED (2026-12-19, before running):
  Spins     : src/delbo_spin.load_spins (consistent sign), any |beta|.
  Extreme   : |beta| >= 50 deg.
  Calibration: census family members with a census age (> 0 Myr), 3 <= D <= 50 km, 2.1 < a < 3.3.
    C1 per family (>= 15 spin members): f_ext vs log10(age); one-sided Spearman (positive).
    C2 pooled logistic regression: extreme ~ log10(age) + log10(D) + log10(a); the age coefficient
       must be > 0 (one-sided) for the clock to work.  If it is not, the clock fails and we stop at C2.
  Application (only if C2 passes): for each target sample, the age that maximises the pooled-model
    likelihood of its |beta| flags (given each body's D and a), with a profile-likelihood 68% range.
    Targets: DELBO leg (non-family dark, 2.15 < a < 2.366, sin i < 0.3, inside Delbo's V);
             THEMIS halo (non-family dark, outer low-i, inside the 3.117 V, a < 3.117);
             background controls: non-family bodies in each region (no single age expected).
    Sanity checks: the census-age families themselves, fitted the same way (leave-one-out).
  Known caveats: pole-inversion selection biases (low-|beta| solutions are harder); collisions reset
    spins; YORP cycles; Slivan states.  All of these blur the clock.
Output: results/obliquity_clock.txt
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS
from catalog import family_table

ROOT = Path(__file__).resolve().parents[1]
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s); out.append(s)

m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV", "number", "fin"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
m = m.merge(DS.load_spins(), on="number")
m = m[m.D.notna() & (m.a > 2.1) & (m.a < 3.3)]
m["ext"] = (np.abs(m.beta) >= 50).astype(float)
ft = family_table().set_index("fin")
m["age"] = m.fin.map(ft.age)
cal = m[m.age.notna() & (m.age > 0) & (m.D >= 3) & (m.D <= 50)].copy()
P(f"calibration bodies: {len(cal)} in {cal.fin.nunique()} families; overall f_ext = {cal.ext.mean():.2f}")

# C1
fam = cal.groupby("fin").agg(n=("ext", "size"), f=("ext", "mean"), age=("age", "first"), D=("D", "median"))
fam = fam[fam.n >= 15]; fam["name"] = ft.loc[fam.index, "name"].values
r, p2 = stats.spearmanr(np.log10(fam.age), fam.f)
P(f"C1: {len(fam)} families with >=15 spins; Spearman rho(f_ext, log age) = {r:+.2f}, one-sided p = {p2/2 if r > 0 else 1 - p2/2:.3g}")
P(fam.sort_values("age")[["name", "n", "age", "D", "f"]].round(2).to_string())


def logit_fit(X, y):
    w = np.zeros(X.shape[1])
    for _ in range(100):
        p = 1 / (1 + np.exp(-X @ w)); H = X.T @ (X * (p * (1 - p))[:, None]) + 1e-9 * np.eye(X.shape[1])
        step = np.linalg.solve(H, X.T @ (y - p)); w += step
        if np.max(np.abs(step)) < 1e-8:
            break
    return w, np.sqrt(np.diag(np.linalg.inv(H)))


def design(age_myr, D, a):
    return np.column_stack([np.ones_like(D), np.log10(age_myr), np.log10(D), np.log10(a)])


w, se = logit_fit(design(cal.age.values, cal.D.values, cal.a.values), cal.ext.values)
z = w[1] / se[1]
P(f"C2 pooled logistic: coef log10(age) = {w[1]:+.3f} ± {se[1]:.3f} (z = {z:.2f}, one-sided p = {stats.norm.sf(z):.3g}); "
  f"log10(D) {w[2]:+.3f} ± {se[2]:.3f}; log10(a) {w[3]:+.3f} ± {se[3]:.3f}")
passed = stats.norm.sf(z) < 0.05
P(f"C2 {'PASSES' if passed else 'FAILS'} -> {'apply the clock' if passed else 'stop: the clock does not work with these data'}")

AGES = np.logspace(1, np.log10(4500), 300)


def fit_age(s, w):
    ll = []
    for A in AGES:
        pp = 1 / (1 + np.exp(-design(np.full(len(s), A), s.D.values, s.a.values) @ w))
        pp = np.clip(pp, 1e-9, 1 - 1e-9); ll.append(np.sum(s.ext * np.log(pp) + (1 - s.ext) * np.log(1 - pp)))
    ll = np.array(ll); k = np.argmax(ll); ok = AGES[ll >= ll[k] - 0.5]
    return AGES[k], ok.min(), ok.max()


if passed:
    P("\nleave-one-out check on census families (true age vs clock age, Myr):")
    res = []
    for fin, g in cal.groupby("fin"):
        if len(g) < 15:
            continue
        rest = cal[cal.fin != fin]; w1, _ = logit_fit(design(rest.age.values, rest.D.values, rest.a.values), rest.ext.values)
        A, lo, hi = fit_age(g, w1); res.append((ft.loc[fin, "name"], g.age.iloc[0], A, lo, hi))
        P(f"   {ft.loc[fin, 'name']:14s} true {g.age.iloc[0]:6.0f}  clock {A:6.0f} ({lo:.0f}-{hi:.0f})")
    R = pd.DataFrame(res, columns=["name", "true", "clock", "lo", "hi"])
    rr, pp = stats.spearmanr(np.log10(R.true), np.log10(R.clock))
    P(f"   LOO Spearman(true, clock) = {rr:+.2f} (p = {pp:.3g}); fraction of true ages inside the 68% range: {np.mean((R.true >= R.lo) & (R.true <= R.hi)):.2f}")
    nf = m[(m.kv == 0) & m.fin.isna() & (m.D >= 3) & (m.D <= 50)]
    dark = nf[(nf.pV < 0.12) & (nf.cls != "Sd")]
    T = {"DELBO leg": dark[(dark.a > 2.15) & (dark.a < 2.366) & (dark.sini < 0.3) & ((2.366 - dark.a) * dark.D <= 1.69)],
         "THEMIS halo leg": dark[(dark.a > 2.96) & (dark.a < 3.117) & (dark.sini < 0.2) & ((3.117 - dark.a) * dark.D <= 1.18)]}
    for rn, (a0, a1) in {"inner": (2.15, 2.5), "middle": (2.5, 2.82), "pristine": (2.82, 2.96), "outer": (2.96, 3.3)}.items():
        T[f"background {rn}"] = nf[(nf.a > a0) & (nf.a < a1)]
    P("\nclock ages (Myr; 68% profile range):")
    for k, s in T.items():
        A, lo, hi = fit_age(s, w)
        P(f"   {k:20s} N={len(s):4d} f_ext={s.ext.mean():.2f}  age {A:6.0f} ({lo:.0f}-{hi:.0f})")
(ROOT / "results" / "obliquity_clock.txt").write_text("\n".join(out) + "\n")

# ---------------- EXPLORATORY (after seeing the results above) ----------------
# 1) Same-region contrast: Delbo leg vs inner dark non-family bodies NOT in the leg.
# 2) Drift-selection bias: inside known families, are members far out on the V legs (large u/C) more
#    extreme than members near the vertex?  If so, any V-leg sample is biased old.
P("\nEXPLORATORY")
nf = m[(m.kv == 0) & m.fin.isna() & (m.D >= 3) & (m.D <= 50)]
dk = nf[(nf.pV < 0.12) & (nf.cls != "Sd") & (nf.a > 2.15) & (nf.a < 2.5) & (nf.sini < 0.3)]
leg = (dk.a < 2.366) & ((2.366 - dk.a) * dk.D <= 1.69)
t = [[int(dk.ext[leg].sum()), int((1 - dk.ext[leg]).sum())], [int(dk.ext[~leg].sum()), int((1 - dk.ext[~leg]).sum())]]
P(f"Delbo leg f_ext {t[0][0]}/{sum(t[0])} vs other inner dark non-family {t[1][0]}/{sum(t[1])}: Fisher one-sided p = {stats.fisher_exact(t, 'greater')[1]:.3g}")
env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv").set_index("fin")
c2 = cal[cal.fin.isin(env.index)].copy()
c2["ac"] = env.loc[c2.fin.astype(int), "ac"].values; c2["Cenv"] = env.loc[c2.fin.astype(int), "Cenv"].values
H = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["number", "H"])
c2 = c2.merge(H, on="number"); c2["uC"] = np.abs(c2.a - c2.ac) * 10 ** (-0.2 * c2.H) / c2.Cenv
for lo, hi in [(0, 0.33), (0.33, 0.66), (0.66, 10)]:
    w = (c2.uC >= lo) & (c2.uC < hi)
    P(f"   family members at u/C in [{lo},{hi}): f_ext {DS.frac(c2.ext[w] > 0)}")
(ROOT / "results" / "obliquity_clock.txt").write_text("\n".join(out) + "\n")
