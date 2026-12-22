"""Idea 7b — 3-um hydration of large dark asteroids from SPHEREx DR1 (photometry: src/spherex_asteroid.py).

PRE-REGISTERED (2026-12-22, before any big-body photometry was run):
Sample: numbered asteroids with WISE pV < 0.10, D >= 50 km, 2.1 < a < 3.3 au (431 bodies).
Per body (points with ok = 1, flux > 0, chi2r < 5 x the body's median chi2r; reflectance = flux / 5778 K
blackbody, normalised at 1.0-1.3 um):
  depth3 = 1 - median R(2.75-3.00 um) / median R(2.20-2.60 um); error by bootstrap over points (500).
  Measurable if >= 3 points in each window and >= 20 points in total.  Thermal emission only raises
  R(2.75-3.00), so depth3 is a lower bound (worst for small r); r at the band points is recorded.
  "Hydrated" = depth3 >= 0.10 and depth3 > 2 x its error.
Flux sanity: median flux at 0.75-1.0 um must be within a factor 3 of that expected from the Horizons V
  (3640 Jy x 10^(-V/2.5) x 1.25); otherwise the body is flagged as confused and dropped.
Gaia DR4 0.7-um band (Fe-bearing phyllosilicates, an independent hydration tracer):
  band07 = 1 - mean R(690, 730, 770 nm) / linear continuum through mean R(520, 560) and mean R(850, 890).
Tests:
  V  (validation; must pass before S1-S3 are interpreted): Spearman rho(depth3, band07) > 0 with
     one-sided p < 0.05, AND the hydrated fraction is higher among band07 >= 0.03 bodies than among
     band07 < 0.01 bodies (Fisher one-sided p < 0.05).  (Literature: bodies with the 0.7-um band almost
     always show the 3-um band; the converse does not hold.)
  S1 (descriptive): hydrated fraction by zone: inner 2.1-2.5, middle 2.5-2.82, pristine 2.82-2.96,
     outer 2.96-3.3 au.
  S2 (Delbo primordial family, descriptive): depth3 of measurable dark bodies on the Delbo inward leg
     ((2.366 - a) D <= 1.69 au km, a < 2.366, sin i < 0.3, not in a known family) vs other inner-belt
     dark bodies; one parent predicts a common hydration state on the leg.
  S3 (exploratory; follows the post-hoc D >= 100 km prograde hint): hydrated fraction of prograde vs
     retrograde bodies with D >= 100 km and a pole (|beta| >= 15); Fisher two-sided.  No prediction.
Output: results/spherex_bigbodies.csv, results/spherex_bigbodies.txt
Usage: .venv/bin/python src/spherex_bigbodies.py targets   # writes ledger/spherex_targets.txt
       caffeinate -i .venv/bin/python src/spherex_asteroid.py batch ledger/spherex_targets.txt 3
       .venv/bin/python src/spherex_bigbodies.py report
"""
import ast, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))

ROOT = Path(__file__).resolve().parents[1]; SX = ROOT / "results" / "spherex"
ZONES = [("inner", 2.1, 2.5), ("middle", 2.5, 2.82), ("pristine", 2.82, 2.96), ("outer", 2.96, 3.3)]


def sample():
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["number", "a", "sini", "D", "pV", "H"])
    m = m[m.number.notna()].copy(); m["number"] = m.number.astype(int)
    m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values[m.index]
    return m[(m.pV < 0.10) & (m.D >= 50) & (m.a > 2.1) & (m.a < 3.3)].sort_values("D", ascending=False)


def band07():
    g = pd.read_csv(ROOT / "data" / "gaia" / "dr4_spectra.csv", usecols=["number_mp", "wavelength", "reflectance_spectrum"])
    out = {}
    for n, w, r in zip(g.number_mp, g.wavelength, g.reflectance_spectrum):
        w = np.array(ast.literal_eval(w)); r = np.array(ast.literal_eval(r), dtype=float)
        R = lambda x: r[np.argmin(np.abs(w - x))]
        l, rr = np.mean([R(520), R(560)]), np.mean([R(850), R(890)])
        cont = l + (rr - l) * (730 - 540) / (870 - 540)
        out[int(n)] = 1 - np.mean([R(690), R(730), R(770)]) / cont
    return out


def depth(t, rng):
    f = SX / f"{t}.csv"
    if not f.exists() or f.read_text().startswith("none"):
        return None
    d = pd.read_csv(f); d = d[(d.ok == 1) & (d.flux_uJy > 0)]
    if len(d) < 20:
        return dict(n=len(d))
    d = d[d.chi2r < 5 * d.chi2r.median()]
    lam = d.lam_um.values; bb = lam ** -3 / (np.exp(14388 / (lam * 5778)) - 1); R = d.flux_uJy.values / bb
    nrm = (lam > 1.0) & (lam < 1.3); kb = (lam >= 2.75) & (lam <= 3.0); kc = (lam >= 2.2) & (lam <= 2.6)
    res = dict(n=len(d), n_band=int(kb.sum()), n_cont=int(kc.sum()), flux09=float(np.median(d.flux_uJy[(lam > 0.75) & (lam < 1.0)])) if ((lam > 0.75) & (lam < 1.0)).any() else np.nan,
               r_band=float(d.r[kb].median()) if kb.any() else np.nan)
    if kb.sum() < 3 or kc.sum() < 3 or nrm.sum() < 3:
        return res
    R = R / np.median(R[nrm]); res["depth3"] = float(1 - np.median(R[kb]) / np.median(R[kc]))
    bs = [1 - np.median(rng.choice(R[kb], kb.sum())) / np.median(rng.choice(R[kc], kc.sum())) for _ in range(500)]
    res["e_depth3"] = float(np.std(bs)); return res


def report():
    import spherex_asteroid as S, delbo_spin as DS
    rng = np.random.default_rng(7); s = sample(); b7 = band07(); out = []
    def P(*x):
        t = " ".join(map(str, x)); print(t); out.append(t)
    rows = []
    for _, o in s.iterrows():
        r = depth(str(o.number), rng)
        if r is None:
            continue
        r.update(number=int(o.number), a=o.a, sini=o.sini, D=o.D, pV=o.pV, H=o.H, kv=int(o.kv), band07=b7.get(int(o.number), np.nan))
        rows.append(r)
    T = pd.DataFrame(rows)
    P(f"bodies with SPHEREx output: {len(T)} of {len(s)}")
    # flux sanity against Horizons V near quadrature (median V over the run's days is not stored, so use H:
    # V ~ H + 5 log10(r delta) + phase term; checked loosely at factor 3 using r_band and delta ~ sqrt(r^2 - 1))
    dl = np.sqrt(np.clip(T.r_band ** 2 - 1, 0.3, None)); Vq = T.H + 5 * np.log10(T.r_band * dl) + 0.9
    T["flux_exp"] = 3640e6 * 10 ** (-Vq / 2.5) * 1.25; T["flux_ratio"] = T.flux09 / T.flux_exp
    T["ok_flux"] = (T.flux_ratio > 1 / 3) & (T.flux_ratio < 3)
    M = T[T.depth3.notna() & T.ok_flux].copy()
    P(f"measurable (>= 3 points in band and continuum, flux sane): {len(M)}; dropped as confused: {int((T.depth3.notna() & ~T.ok_flux).sum())}")
    M["hyd"] = (M.depth3 >= 0.10) & (M.depth3 > 2 * M.e_depth3)
    P(f"hydrated (depth3 >= 0.10 and > 2 sigma): {int(M.hyd.sum())} of {len(M)} = {M.hyd.mean():.2f}; median depth3 {M.depth3.median():.3f}")
    # V
    G = M[M.band07.notna()]
    rho, p2 = stats.spearmanr(G.depth3, G.band07); p1 = p2 / 2 if rho > 0 else 1 - p2 / 2
    pos, neg = G[G.band07 >= 0.03], G[G.band07 < 0.01]
    tab = [[int(pos.hyd.sum()), int((~pos.hyd).sum())], [int(neg.hyd.sum()), int((~neg.hyd).sum())]]
    pf = stats.fisher_exact(tab, alternative="greater")[1]
    V = (rho > 0) and (p1 < 0.05) and (pf < 0.05)
    P(f"\nV: Spearman rho(depth3, band07) = {rho:+.2f} (one-sided p = {p1:.3g}, N = {len(G)}); hydrated fraction "
      f"band07>=0.03: {pos.hyd.mean():.2f} (N={len(pos)}) vs band07<0.01: {neg.hyd.mean():.2f} (N={len(neg)}), Fisher p = {pf:.3g}"
      f"  -> {'PASS' if V else 'FAIL'}")
    P("\nS1 hydrated fraction by zone:")
    for z, lo, hi in ZONES:
        k = (M.a >= lo) & (M.a < hi); P(f"  {z:9s} {int(M.hyd[k].sum()):3d}/{int(k.sum()):3d} = {M.hyd[k].mean() if k.any() else np.nan:.2f}  median depth3 {M.depth3[k].median():.3f}")
    leg = (M.kv == 0) & (M.a < 2.366) & (M.sini < 0.3) & ((2.366 - M.a) * M.D <= 1.69)
    inn = (M.a < 2.5) & ~leg
    P(f"\nS2 Delbo leg: N = {int(leg.sum())}; depth3 = {', '.join(f'{int(n)}:{d:.2f}±{e:.2f}' for n, d, e in zip(M.number[leg], M.depth3[leg], M.e_depth3[leg]))}")
    P(f"   other inner-belt dark (N = {int(inn.sum())}): hydrated {M.hyd[inn].mean():.2f}, median depth3 {M.depth3[inn].median():.3f}")
    sp = DS.load_spins(); sp = sp[np.abs(sp.beta) >= 15].set_index("number").beta
    B = M[(M.D >= 100) & M.number.isin(sp.index)].copy(); B["pro"] = sp.loc[B.number].values > 0
    tab = [[int((B.pro & B.hyd).sum()), int((B.pro & ~B.hyd).sum())], [int((~B.pro & B.hyd).sum()), int((~B.pro & ~B.hyd).sum())]]
    P(f"\nS3 (exploratory) D>=100 with poles: prograde hydrated {tab[0][0]}/{sum(tab[0])}, retrograde {tab[1][0]}/{sum(tab[1])}; "
      f"Fisher p = {stats.fisher_exact(tab)[1]:.3g}")
    if not V:
        P("\nValidation FAILED: S1-S3 are not interpretable as hydration measurements.")
    T.to_csv(ROOT / "results" / "spherex_bigbodies.csv", index=False)
    (ROOT / "results" / "spherex_bigbodies.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "targets":
        s = sample(); f = ROOT / "ledger" / "spherex_targets.txt"
        f.write_text("# number D pV a (dark D>=50 km, 2.1-3.3 au)\n" + "\n".join(f"{int(n)} {d:.0f} {p:.3f} {a:.3f}" for n, d, p, a in zip(s.number, s.D, s.pV, s.a)) + "\n")
        print(len(s), "targets ->", f)
    else:
        report()
