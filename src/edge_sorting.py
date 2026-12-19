"""Resonance-edge sorting vs a family spin step.

Known effect (Hanus et al. 2011): Yarkovsky drift + resonances as one-way exits leave the inner side
of a resonance prograde-rich and the outer side retrograde-rich.  In a zone bounded by resonances on
both sides this alone produces a retrograde->prograde gradient across the zone, which a spin-step
detector can mistake for a family.  This test asks whether a family step is needed BEYOND edge sorting.

PRE-REGISTERED (2026-12-19, before fitting):
  Bodies: combined spins, |beta| >= 15, D <= 100 km (WISE D; else D from H with the region pV).
  Model E (edge sorting, 5 params): edge layers (a - a_lo) D <= K_lo (retro prob p_lo) and
    (a_hi - a) D <= K_hi (p_hi); elsewhere p_mid.  Overlap -> the layer with the smaller d/K.
  Model EF (E + family, 9 params): additionally a family V at a_c with K_f; bodies with
    |a - a_c| D <= K_f get p_in (a < a_c) / p_out (a > a_c), overriding the edge zones.
    A family must have p_in > p_out (Yarkovsky sense).
  Statistic: dlnL = lnL(EF) - lnL(E) (grids: K_lo, K_hi, K_f in 8 log steps 0.15-6 au km;
    a_c every 0.006 au, >= 0.02 au from the edges).  Null: parametric bootstrap from the best-fit E
    (200 replicas, each refit with both models).  p = fraction of replicas with dlnL >= observed.
  Samples (non-family = outside all known V envelopes):
    CYBELE     dark+bright non-family, 3.278 < a < 3.579 (2:1 to 7:4), sin i < 0.30
    INNER_DARK  non-family dark (pV < 0.12, not Sd), a_lo = 2.10 (nu6), a_hi = 2.502 (3:1), sin i < 0.30
    INNER_BRIGHT non-family bright, same (control)
  Decision: a family step is claimed only if p < 0.05 AND the fitted a_c is stable (bootstrap of the
  real data, 68% range reported).
Output: results/edge_sorting.txt
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS

ROOT = Path(__file__).resolve().parents[1]
KS = np.logspace(np.log10(0.15), np.log10(6.0), 8)
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s, flush=True); out.append(s)


def ll(k, n):
    p = np.clip(np.where(n > 0, k / np.maximum(n, 1), 0.5), 1e-9, 1 - 1e-9)
    return k * np.log(p) + (n - k) * np.log(1 - p)


def edge_zones(a, D, alo, ahi):
    """zone index per (K_lo, K_hi) combo: 0 lo layer, 1 hi layer, 2 middle.  shape (C, N)."""
    dlo, dhi = (a - alo) * D, (ahi - a) * D
    Z = []
    for Kl in KS:
        for Kh in KS:
            inl, inh = dlo <= Kl, dhi <= Kh
            both = inl & inh; pick_l = dlo / Kl <= dhi / Kh
            z = np.full(len(a), 2); z[inl] = 0; z[inh] = 1; z[both & pick_l] = 0
            Z.append(z)
    return np.array(Z)


def fit_E(EZ, r):
    best = -np.inf
    for z in EZ:
        L = sum(ll(r[z == j].sum(), (z == j).sum()) for j in range(3))
        best = max(best, L)
    return best


def fit_EF(EZ, fam, r):
    """fam: list of (inV_lo, inV_hi) boolean pairs over (a_c, K_f).  Returns best lnL and its a_c index."""
    best, arg = -np.inf, None
    R = r.astype(float)
    # edge-zone one-hot (C, N, 3)
    for fi, (lo, hi) in enumerate(fam):
        nl, nh = lo.sum(), hi.sum()
        if nl < 5 or nh < 5:
            continue
        kl, kh = R[lo].sum(), R[hi].sum()
        if kl / nl <= kh / nh:
            continue
        rest = ~(lo | hi)
        Lf = ll(kl, nl) + ll(kh, nh)
        for z in EZ:
            L = Lf + sum(ll(R[rest & (z == j)].sum(), (rest & (z == j)).sum()) for j in range(3))
            if L > best:
                best, arg = L, fi
    return best, arg


def run(name, a, D, r, alo, ahi, nboot=200, seed=0):
    EZ = edge_zones(a, D, alo, ahi)
    acs = np.arange(alo + 0.02, ahi - 0.0199, 0.006)
    fam, lab = [], []
    for ac in acs:
        for Kf in KS:
            inV = np.abs(a - ac) * D <= Kf
            fam.append((inV & (a < ac), inV & (a > ac))); lab.append((ac, Kf))
    LE = fit_E(EZ, r); LF, fi = fit_EF(EZ, fam, r); obs = LF - LE
    # best E parameters for the parametric bootstrap
    bestz, bl = None, -np.inf
    for z in EZ:
        L = sum(ll(r[z == j].sum(), (z == j).sum()) for j in range(3))
        if L > bl:
            bl, bestz = L, z
    pz = np.array([r[bestz == j].mean() if (bestz == j).any() else 0.5 for j in range(3)])
    rng = np.random.default_rng(seed); null = []
    for _ in range(nboot):
        rb = (rng.random(len(a)) < pz[bestz]).astype(float)
        null.append(fit_EF(EZ, fam, rb)[0] - fit_E(EZ, rb))
    p = float(np.mean(np.array(null) >= obs))
    ac_b = []
    for _ in range(50):
        j = rng.integers(0, len(a), len(a))
        EZj = EZ[:, j]; famj = [(lo[j], hi[j]) for lo, hi in fam]
        _, f = fit_EF(EZj, famj, r[j]); ac_b.append(lab[f][0] if f is not None else np.nan)
    zlab = ["lo layer", "hi layer", "middle"]
    P(f"{name}: N={len(a)}  best E: retro fractions " + ", ".join(f"{zlab[j]} {pz[j]:.2f} (n={(bestz == j).sum()})" for j in range(3)))
    P(f"   EF best family a_c = {lab[fi][0]:.3f}, K_f = {lab[fi][1]:.2f}; dlnL(EF - E) = {obs:.2f}; "
      f"parametric-bootstrap p = {p:.3f} (null 95% {np.quantile(null, .95):.2f}); a_c bootstrap 68% "
      f"{np.nanquantile(ac_b, .16):.3f}-{np.nanquantile(ac_b, .84):.3f}")
    return obs, p


if __name__ == "__main__":
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "H", "D", "pV", "number"])
    m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
    m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
    m = m.merge(DS.load_spins(), on="number"); m = m[(np.abs(m.beta) >= 15) & (m.kv == 0) & (m.sini < 0.30)]
    cy = m[(m.a > 3.278) & (m.a < 3.579)].copy()
    cy["Dz"] = np.where(cy.D.notna(), cy.D, 1329 / np.sqrt(0.06) * 10 ** (-cy.H / 5))
    cy = cy[cy.Dz <= 100]
    inner = m[(m.a > 2.10) & (m.a < 2.502) & m.D.notna() & m.pV.notna() & (m.D <= 100)]
    dark = inner[(inner.pV < 0.12) & (inner.cls != "Sd")]; bright = inner[inner.pV >= 0.12]
    for name, s, lo, hi in ([] if "--explore" in sys.argv else [("CYBELE", cy, 3.278, 3.579), ("INNER_DARK", dark, 2.10, 2.502), ("INNER_BRIGHT", bright, 2.10, 2.502)]):
        run(name, s.a.values, (s.Dz if "Dz" in s else s.D).values, (s.beta.values < 0).astype(float), lo, hi)
    if "--explore" not in sys.argv: (ROOT / "results" / "edge_sorting.txt").write_text("\n".join(out) + "\n")


# ---------------- EXPLORATORY (after the pre-registered fits) ----------------
def profile(name, a, D, r, alo, ahi, acs):
    EZ = edge_zones(a, D, alo, ahi); LE = fit_E(EZ, r)
    for ac in acs:
        fam = [((np.abs(a - ac) * D <= K) & (a < ac), (np.abs(a - ac) * D <= K) & (a > ac)) for K in KS]
        L, f = fit_EF(EZ, fam, r)
        P(f"   {name} profile a_c = {ac:.3f}: dlnL(EF - E) = {L - LE:6.2f}" + (f" (K_f {KS[f]:.2f})" if f is not None else ""))


if __name__ == "__main__" and "--explore" in sys.argv:
    out.clear(); P("EXPLORATORY")
    profile("INNER_DARK", dark.a.values, dark.D.values, (dark.beta.values < 0).astype(float), 2.10, 2.502,
            [2.30, 2.33, 2.358, 2.366, 2.38, 2.40, 2.43, 2.45, 2.474, 2.49])
    import dr4_spins
    du = DS.load_spins("durech").number; g4 = dr4_spins.load_dr4_spins((0, 16, 64)).number
    for lab, w in [("Durech-only poles", cy.number.isin(du)), ("DR4-only poles", cy.number.isin(g4) & ~cy.number.isin(du)),
                   ("D < 15 km", cy.Dz < 15), ("D >= 15 km", cy.Dz >= 15), ("sin i < 0.15", cy.sini < 0.15), ("sin i >= 0.15", cy.sini >= 0.15)]:
        s = cy[w]; r = (s.beta.values < 0).astype(float)
        inn, outr = s.a < 3.40, s.a > 3.43
        P(f"   CYBELE {lab:18s} N={len(s):3d}: retro a<3.40 {DS.frac(s.beta[inn] < 0)}; a>3.43 {DS.frac(s.beta[outr] < 0)}")
    (ROOT / "results" / "edge_sorting_explore.txt").write_text("\n".join(out) + "\n")
