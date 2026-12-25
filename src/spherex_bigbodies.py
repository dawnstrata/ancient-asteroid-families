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
AMENDMENT (2026-12-23, after launch but BEFORE any photometry was analysed; requested via the coordinating
session for the user):
  C  (controls; must pass with V): negatives = the 40 largest S-class bodies (pV > 0.15, D >= 50 km,
     2.1-3.3 au; (2) Pallas excluded: misclassified B type with a known strong 3-um band), measured with the
     same code.  Positives = known hydrated Ch types (51) Nemausa, (13) Egeria, (19) Fortuna (13 is added as a
     target; 51 and 19 are in the main sample).  PASS if the S-type hydrated fraction is <= 0.15 AND at
     least 2 of the 3 positives are hydrated.
  H3 (replaces S3; pre-registered hypothesis): the prograde lean of D >= 100 km bodies (38/59, found post hoc)
     is primordial spin, not a compositional subpopulation.  Prediction: hydrated fraction does NOT differ
     between prograde and retrograde D >= 100 km bodies (Fisher two-sided p >= 0.05).  Control: the same
     comparison for D = 50-100 km bodies (no lean there), plus a spin-label permutation null (2000) for
     the difference in hydrated fraction.  A difference at D >= 100 km (p < 0.05) that is absent in the
     control would point to a compositional subpopulation behind the lean.
  Data yield: usable images per object (ok photometry points / candidate exposures) is reported.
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


# continuum window. Pre-registered: 2.2-2.6 um. POST HOC (2026-12-24, after control C failed): the S-type median
# spectrum steps down ~17% at the detector-3/4 boundary (2.42 um), so the pre-registered window straddles a
# cross-detector calibration step; the post-hoc variant uses a detector-4-only continuum, 2.42-2.65 um.
CONT = (2.2, 2.6)
TAG = ""


RELEASES = [""]   # file suffixes pooled: "" = DR1 (<n>.csv), "_qr3" = QR3 supplement (<n>_qr3.csv); §9e


def _release(t, suf):
    """One release's photometry: (nrows, filtered frame) or None if the file is absent/empty."""
    f = SX / f"{t}{suf}.csv"
    if not f.exists() or f.stat().st_size == 0 or f.read_text().startswith("none"):
        return None
    d = pd.read_csv(f); nrow = len(d)
    if "flux_uJy" not in d:  # every exposure flagged (no fit at all)
        return nrow, d.iloc[0:0]
    d = d[(d.ok == 1) & (d.flux_uJy > 0)]
    return nrow, d


def _norm(d):
    """Reflectance proxy normalised by this release's own median R(1.0-1.3 um); None if < 3 points there."""
    d = d[d.chi2r < 5 * d.chi2r.median()]
    lam = d.lam_um.values; bb = lam ** -3 / (np.exp(14388 / (lam * 5778)) - 1); R = d.flux_uJy.values / bb
    nrm = (lam > 1.0) & (lam < 1.3)
    return (d, lam, R / np.median(R[nrm])) if nrm.sum() >= 3 else (d, lam, None)


def depth(t, rng):
    rel = [r for r in (_release(t, s) for s in RELEASES) if r is not None]
    if not rel:
        return None
    nrow = sum(r[0] for r in rel); n = sum(len(r[1]) for r in rel)
    if n < 20:
        return dict(n=n, n_rows=nrow)
    parts = [_norm(r[1]) for r in rel if len(r[1])]
    d = pd.concat([p[0] for p in parts]); lam_all = d.lam_um.values
    good = [p for p in parts if p[2] is not None]
    lam = np.concatenate([p[1] for p in good]) if good else np.array([]); R = np.concatenate([p[2] for p in good]) if good else np.array([])
    kb = (lam >= 2.75) & (lam <= 3.0); kc = (lam >= CONT[0]) & (lam <= CONT[1])
    k09 = (lam_all > 0.75) & (lam_all < 1.0); kb_all = (lam_all >= 2.75) & (lam_all <= 3.0)
    res = dict(n=len(d), n_rows=nrow, n_band=int(kb_all.sum()), n_cont=int(((lam_all >= CONT[0]) & (lam_all <= CONT[1])).sum()),
               flux09=float(np.median(d.flux_uJy[k09])) if k09.any() else np.nan,
               r_band=float(d.r[kb_all].median()) if kb_all.any() else np.nan)
    if not good or kb.sum() < 3 or kc.sum() < 3:
        return res
    res["depth3"] = float(1 - np.median(R[kb]) / np.median(R[kc]))
    bs = [1 - np.median(rng.choice(R[kb], kb.sum())) / np.median(rng.choice(R[kc], kc.sum())) for _ in range(500)]
    res["e_depth3"] = float(np.std(bs)); return res


def release_check(ts):
    """§9e: median QR3/DR1 ratio of normalised R in 1.9-2.4 and 2.42-2.65 um over bodies with >= 3 points per window per release."""
    rat = {w: [] for w in ((1.9, 2.4), (2.42, 2.65))}
    for t in ts:
        a, b = _release(t, ""), _release(t, "_qr3")
        if not a or not b or len(a[1]) == 0 or len(b[1]) == 0:
            continue
        A, B = _norm(a[1]), _norm(b[1])
        if A[2] is None or B[2] is None:
            continue
        for (lo, hi) in rat:
            ka, kb = (A[1] >= lo) & (A[1] <= hi), (B[1] >= lo) & (B[1] <= hi)
            if ka.sum() >= 3 and kb.sum() >= 3:
                rat[(lo, hi)].append(np.median(B[2][kb]) / np.median(A[2][ka]))
    return {w: (float(np.median(v)) if v else np.nan, len(v)) for w, v in rat.items()}


def report(extra=()):
    import spherex_asteroid as S, delbo_spin as DS
    rng = np.random.default_rng(7); s = sample(); b7 = band07(); out = list(extra)
    def P(*x):
        t = " ".join(map(str, x)); print(t); out.append(t)
    rows = []
    for _, o in s.iterrows():
        r = depth(str(int(o.number)), rng)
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
    def h3(sel, label):
        B = M[sel & M.number.isin(sp.index)].copy(); B["pro"] = sp.loc[B.number].values > 0
        tab = [[int((B.pro & B.hyd).sum()), int((B.pro & ~B.hyd).sum())], [int((~B.pro & B.hyd).sum()), int((~B.pro & ~B.hyd).sum())]]
        pf = stats.fisher_exact(tab)[1] if min(map(sum, tab)) > 0 else np.nan
        diff = B.hyd[B.pro].mean() - B.hyd[~B.pro].mean()
        null = [(lambda pr: B.hyd.values[pr].mean() - B.hyd.values[~pr].mean())(rng.permutation(B.pro.values)) for _ in range(2000)]
        pp = float(np.mean(np.abs(null) >= abs(diff)))
        P(f"  {label}: prograde {tab[0][0]}/{sum(tab[0])} hydrated, retrograde {tab[1][0]}/{sum(tab[1])}; "
          f"diff {diff:+.2f}; Fisher p = {pf:.3g}; permutation p = {pp:.3g}")
        return pf
    P("\nH3 (pre-registered: no hydration difference by spin sense at D >= 100 km)")
    p100 = h3(M.D >= 100, "D >= 100 km  ")
    pctl = h3((M.D >= 50) & (M.D < 100), "D 50-100 (control)")
    P(f"  -> {'prediction holds (no difference)' if (np.isnan(p100) or p100 >= 0.05) else 'DIFFERENCE at D >= 100 km' + (' (absent in control)' if (np.isnan(pctl) or pctl >= 0.05) else ' (also in control)')}")
    # controls
    neg = [l.split()[0] for l in open(ROOT / "ledger" / "spherex_controls.txt") if l.strip() and not l.startswith("#") and l.split()[0] != "13"]
    cr = [depth(t, rng) for t in neg]; cr = [r for r in cr if r and "depth3" in r]
    hn = [(r["depth3"] >= 0.10) and (r["depth3"] > 2 * r["e_depth3"]) for r in cr]
    pos = {}
    for t in ("51", "13", "19"):
        r = depth(t, rng); pos[t] = (r["depth3"], r["e_depth3"], (r["depth3"] >= 0.10) and (r["depth3"] > 2 * r["e_depth3"])) if r and "depth3" in r else None
    npos = sum(1 for v in pos.values() if v and v[2]); fneg = np.mean(hn) if hn else np.nan
    C = (len(hn) > 0) and (fneg <= 0.15) and (npos >= 2)
    P(f"\nC: S-type negatives measurable {len(hn)} of {len(neg)}; hydrated {sum(hn)} (fraction {fneg:.2f}; need <= 0.15); median depth3 "
      f"{np.median([r['depth3'] for r in cr]) if cr else np.nan:.3f}")
    P("   positives: " + ", ".join(f"{t}: " + (f"{v[0]:.2f}±{v[1]:.2f} {'hydrated' if v[2] else 'not'}" if v else "not measurable") for t, v in pos.items())
      + f"  -> {'PASS' if C else 'FAIL'}")
    # yield
    import re
    cand = {}
    for lf in (ROOT / "logs").glob("spherex_*.log"):
        if ("qr3" in lf.name) != (RELEASES == ["_qr3"]):   # candidate counts of the release(s) analysed
            continue
        for m_ in re.finditer(r"(?:^|\| )(\d+) (\d+) candidate exposures", lf.read_text(errors="ignore"), re.M):
            cand[m_.group(1)] = int(m_.group(2))
    # n_cand (from logs) counts DR1 + QR3 candidates for most bodies; the DR1 analysis processed n_rows of them
    T["n_cand"] = T.number.astype(str).map(cand); T["yield"] = T.n / T.n_rows
    rl = "+".join("DR1" if r == "" else r.strip("_").upper() for r in RELEASES)
    P(f"\nData yield (main sample, {rl}): candidate exposures (from logs) per body median {T.n_cand.median():.0f}; "
      f"{rl} exposures processed median {T.n_rows.median():.0f}; usable points median {T.n.median():.0f} "
      f"(yield {T['yield'].median():.2f}, 10-90%: {T['yield'].quantile(.1):.2f}-{T['yield'].quantile(.9):.2f}); points in 2.75-3.0 um median {T.n_band.median():.0f}")
    V = V and C
    if not V:
        P("\nValidation/controls FAILED: S1, S2 and H3 are not interpretable as hydration measurements.")
    T.to_csv(ROOT / "results" / f"spherex_bigbodies{TAG}.csv", index=False)
    (ROOT / "results" / f"spherex_bigbodies{TAG}.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "targets":
        s = sample(); f = ROOT / "ledger" / "spherex_targets.txt"
        f.write_text("# number D pV a (dark D>=50 km, 2.1-3.3 au)\n" + "\n".join(f"{int(n)} {d:.0f} {p:.3f} {a:.3f}" for n, d, p, a in zip(s.number, s.D, s.pV, s.a)) + "\n")
        print(len(s), "targets ->", f)
    elif sys.argv[1] in ("report_qr3", "report_pooled"):
        CONT = (2.42, 2.65)   # §9e, pre-registered for the QR3 supplement
        RELEASES = ["_qr3"] if sys.argv[1] == "report_qr3" else ["", "_qr3"]
        TAG = "_qr3" if sys.argv[1] == "report_qr3" else "_pooled"
        print(f"§9e QR3 supplement: releases {RELEASES}, continuum 2.42-2.65 um")
        rc = release_check([str(int(x)) for x in sample().number])
        for (lo, hi), (m, k) in rc.items():
            print(f"release check {lo}-{hi} um: median QR3/DR1 = {m:.3f} over {k} bodies -> {'ok' if 0.9 <= m <= 1.1 else 'DISAGREE'}")
        report(extra=[f"release check {lo}-{hi} um: median QR3/DR1 = {m:.3f} over {k} bodies" for (lo, hi), (m, k) in rc.items()])
    elif sys.argv[1] == "report_posthoc_d4":
        CONT = (2.42, 2.65); TAG = "_posthoc_d4"
        print("POST HOC: detector-4-only continuum 2.42-2.65 um (not pre-registered)")
        report()
    else:
        report()
