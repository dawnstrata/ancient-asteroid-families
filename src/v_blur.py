"""V-blurring calibration (PLAN.md §9h, pre-registered 2026-12-25): YORP-cycle ageing of synthetic families.

A. 1-D Monte Carlo: da/dt = (K1/D) cos(gamma); YORP (averaged): d omega/dt' = s (3c^2 - 1)/2,
   dc/dt' = c (1 - c^2) / omega  (c = cos gamma; t' = t / tau_Y; tau_Y = tau0 (D/1 km)^2 (a/2.5)^2).
   Cycle ends (new c ~ U[-1,1], omega ~ logU[0.5,2], s = +-1) when omega < 0.05 or > 10.
   Self-similar in theta = age / tau_Y: tabulated once -> results/v_blur/table.npz
   (x = Yarkovsky displacement / (K/D), in [-1, 1]; final sign of c).
B. Empirical check on 18 old (>= 1 Gyr, >= 500 members) census families: median of y = |a-a_c| D / K95 over
   y <= 1, data vs model at each tau0 -> chosen tau0.
Usage: v_blur.py table | v_blur.py check
"""
import os, sys, time
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "v_blur"; OUT.mkdir(parents=True, exist_ok=True)
THETA = np.logspace(-2.5, 3, 23)          # age / tau_Y grid
NB = 20000
TAU0S = (5.0, 15.0, 50.0)                 # Myr, 1-km body at 2.5 au
VEJ, VORB = 30.0, 18.0e3                  # m/s at D = 5 km; orbital speed scale (m/s) at ~2.7 au
SIG_DIFF = 0.01                           # au at 4 Gyr (diffusion variant)


def _reset(rng, m, c, w, s):
    k = int(m.sum())
    c[m] = rng.uniform(-1, 1, k); w[m] = np.exp(rng.uniform(np.log(0.5), np.log(2.0), k)); s[m] = rng.choice([-1.0, 1.0], k)


def age_one(theta, n, rng):
    c = np.empty(n); w = np.empty(n); s = np.empty(n); _reset(rng, np.ones(n, bool), c, w, s)
    nstep = int(max(400, np.ceil(theta / 0.02))); dt = theta / nstep
    X = np.zeros(n)
    for _ in range(nstep):
        X += c * dt
        c = np.clip(c + c * (1 - c * c) / w * dt, -1, 1)
        w = w + s * (3 * c * c - 1) / 2 * dt
        m = (w < 0.05) | (w > 10.0)
        if m.any():
            _reset(rng, m, c, w, s)
    return X / theta, np.sign(c)


def build_table():
    rng = np.random.default_rng(20261225); Xs, Ss = [], []
    for th in THETA:
        t0 = time.time(); x, sg = age_one(th, NB, rng); Xs.append(x); Ss.append(sg)
        print(f"theta {th:9.3g}: median |x| {np.median(np.abs(x)):.3f}  q90 {np.quantile(np.abs(x), .9):.3f}  "
              f"{time.time() - t0:.1f}s", flush=True)
    tmp = OUT / "table.tmp.npz"; np.savez(tmp, theta=THETA, x=np.array(Xs), sgn=np.array(Ss)); os.replace(tmp, OUT / "table.npz")


_T = None


def table():
    global _T
    if _T is None:
        z = np.load(OUT / "table.npz"); _T = (z["theta"], z["x"], z["sgn"])
    return _T


def displace(rng, ac, D, age_gyr, pV, tau0, diff=False, vej=VEJ):
    """Physical displacement of fragments of size D (km) from a family at ac after age_gyr.
    Returns (a, retrograde flag)."""
    th_g, X, S = table()
    D = np.asarray(D, float); n = D.size
    tauY = tau0 * 1e-3 * D ** 2 * (ac / 2.5) ** 2                       # Gyr
    j = np.clip(np.rint(np.interp(np.log10(age_gyr / tauY), np.log10(th_g), np.arange(len(th_g)))).astype(int), 0, len(th_g) - 1)
    r = rng.integers(0, X.shape[1], n); x = X[j, r]; sg = S[j, r]
    K = float(vs.C_to_K(age_gyr * 1e-4 * (2.5 / ac) ** 2, pV))
    a = ac + x * K / D + 2 * ac * rng.normal(0, vej * (5.0 / D) / np.sqrt(3), n) / VORB
    if diff:
        a = a + rng.normal(0, SIG_DIFF * np.sqrt(age_gyr / 4.0), n)
    return a, sg < 0


def k95_fit(a, D, step=0.0005):
    lo, hi = np.quantile(a, [0.05, 0.95]); g = np.arange(lo, hi + step, step)
    q = np.array([np.quantile(np.abs(a - x) * D, 0.95) for x in g]); k = int(np.argmin(q))
    return g[k], q[k]


def stat(a, D):
    ac, K = k95_fit(a, D); y = np.abs(a - ac) * D / K
    return float(np.median(y[y <= 1])), ac, K


def check():
    from catalog import family_table, load_families
    out = []
    def P(*x):
        t = " ".join(map(str, x)); print(t); out.append(t)
    ft = family_table(); fams = ft[(ft.age >= 1000) & (ft.nmem >= 500)].sort_values("nmem", ascending=False)
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["desig", "a", "H", "D"])
    mem = load_families(unique=True).merge(m, on="desig", how="inner")
    rng = np.random.default_rng(9); rows = []
    for _, f in fams.iterrows():
        g = mem[mem.fin == f.fin].copy()
        Dh = 1329 / np.sqrt(f.pV) * 10 ** (-g.H / 5); g["Dx"] = np.where(g.D > 0, g.D, Dh)
        g = g[(g.Dx >= 3) & (g.Dx <= 20)]
        if len(g) < 50:
            P(f"{f['name']}: only {len(g)} members with 3-20 km, skipped"); continue
        sd, ac, K = stat(g.a.values, g.Dx.values)
        row = dict(family=f["name"], N=len(g), age=f.age, pV=f.pV, ac=round(ac, 4), data=round(sd, 3))
        for t0 in TAU0S:
            sm = []
            for _ in range(20):
                am, _r = displace(rng, ac, g.Dx.values, f.age / 1e3, f.pV, t0)
                sm.append(stat(am, g.Dx.values)[0])
            row[f"model_{int(t0)}"] = round(float(np.median(sm)), 3)
        rows.append(row)
    T = pd.DataFrame(rows); T.to_csv(ROOT / "results" / "v_blur_check.csv", index=False)
    P("Old-family V sharpness: median of y = |a-a_c| D/K95 over y <= 1 (0.79 sharp edge-piled U^0.35; 0.50 uniform)\n")
    P(T.to_string(index=False))
    dev = {t0: float(np.median(np.abs(T.data - T[f"model_{int(t0)}"]))) for t0 in TAU0S}
    best = min(dev, key=dev.get)
    P("\nmedian |data - model|: " + ", ".join(f"tau0 {int(k)} Myr: {v:.3f}" for k, v in dev.items()))
    P(f"CHOSEN tau0 = {int(best)} Myr (pre-registered rule: grid value minimising the median deviation)")
    P(f"data median over families {T.data.median():.3f}; model medians " +
      ", ".join(f"{int(t0)}: {T[f'model_{int(t0)}'].median():.3f}" for t0 in TAU0S))
    (ROOT / "results" / "v_blur_check.txt").write_text("\n".join(out) + "\n")


def check_sel():
    """PLAN §9i: mocks with ejection core, interlopers and a-window truncation."""
    from catalog import family_table, load_families
    out = []
    def P(*x):
        t = " ".join(map(str, x)); print(t); out.append(t)
    ft = family_table(); fams = ft[(ft.age >= 1000) & (ft.nmem >= 500)].sort_values("nmem", ascending=False)
    env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv").set_index("fin")
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["desig", "a", "e", "sini", "H", "D"])
    allmem = set(load_families(unique=False).desig)
    mem = load_families(unique=True).merge(m, on="desig", how="inner")
    bg = m[~m.desig.isin(allmem)]
    rng = np.random.default_rng(11); rows = []
    T0 = (2.0, 5.0, 15.0, 50.0); SET = [(i, c) for i in (1, 0) for c in (1, 0)]
    for _, f in fams.iterrows():
        g0 = mem[mem.fin == f.fin]; lo, hi = np.quantile(g0.a, [0.005, 0.995])
        dx = lambda d: np.where(d.D > 0, d.D, 1329 / np.sqrt(f.pV) * 10 ** (-d.H / 5))
        g = g0.assign(Dx=dx(g0)); g = g[(g.Dx >= 3) & (g.Dx <= 20)]
        if len(g) < 50:
            continue
        E = env.loc[f.fin]
        b = bg[(bg.a > lo) & (bg.a < hi) & (np.abs(bg.e - E.e0) < 3 * E.se) & (np.abs(bg.sini - E.s0) < 3 * E.ss)]
        b = b.assign(Dx=dx(b)); b = b[(b.Dx >= 3) & (b.Dx <= 20)]
        sd, ac, K = stat(g.a.values, g.Dx.values)
        Dp = f.Dpb if f.Dpb > 0 else 100.0; vesc = max(15.0, 1.18e-3 * Dp / 2 * 1e3)
        row = dict(family=f["name"], N=len(g), N_int=len(b), vesc=round(vesc), data=round(sd, 3))
        for (ii, cc) in SET:
            nint = len(b) if ii else 0; nmod = max(int(0.3 * len(g)), len(g) - nint)
            for t0 in T0:
                sm = []
                for _ in range(20):
                    Dm = rng.choice(g.Dx.values, nmod)
                    am, _r = displace(rng, ac, Dm, f.age / 1e3, f.pV, t0, vej=vesc if cc else VEJ)
                    k = (am > lo) & (am < hi); am, Dm = am[k], Dm[k]
                    if ii:
                        am = np.concatenate([am, b.a.values]); Dm = np.concatenate([Dm, b.Dx.values])
                    sm.append(stat(am, Dm)[0])
                row[f"i{ii}c{cc}_{int(t0)}"] = round(float(np.median(sm)), 3)
        rows.append(row); print(row, flush=True)
    T = pd.DataFrame(rows); T.to_csv(ROOT / "results" / "v_blur_sel.csv", index=False)
    P("§9i: old-family V sharpness (median y over y <= 1) with membership selection in the mocks")
    P("columns iIcC_tau0: I = interlopers on/off, C = big-parent ejection core on/off; primary = i1c1\n")
    P(T[["family", "N", "N_int", "vesc", "data"] + [f"i1c1_{int(t)}" for t in T0]].to_string(index=False))
    P("\nmedian |data - model| per setting:")
    for (ii, cc) in SET:
        dev = {t: float(np.median(np.abs(T.data - T[f"i{ii}c{cc}_{int(t)}"]))) for t in T0}
        P(f"  interlopers {'on ' if ii else 'off'} core {'on ' if cc else 'off'}: " + ", ".join(f"{int(k)}: {v:.3f}" for k, v in dev.items())
          + f"   model medians " + ", ".join(f"{T[f'i{ii}c{cc}_{int(t)}'].median():.3f}" for t in T0))
    dev = {t: float(np.median(np.abs(T.data - T[f"i1c1_{int(t)}"]))) for t in T0}; best = min(dev, key=dev.get)
    P(f"\nCHOSEN tau0 (primary setting) = {best:g} Myr; median deviation {dev[best]:.3f} -> "
      f"{'model FITS (< 0.05)' if dev[best] < 0.05 else 'still NOT a fit (>= 0.05)'}; data median {T.data.median():.3f}")
    (ROOT / "results" / "v_blur_sel.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] != "yorp":
        {"table": build_table, "check": check, "check_sel": check_sel}[sys.argv[1]]()


# ---- PLAN §9j: tau0 from measured YORP accelerations (Durech et al. 2024 Table 1; orbits from JPL SBDB) ----
def tau0_emp(P0_h=6.0):
    d = pd.read_csv(ROOT / "data" / "yorp_detections.csv")
    w0 = 2 * np.pi / (P0_h / 24.0)                                   # rad/day
    c = np.cos(np.radians(d.obliquity_deg))
    tauY = w0 * np.abs(3 * c ** 2 - 1) / (2 * d.upsilon_1e8_rad_d2 * 1e-8) / 365.25e6   # Myr
    return d.assign(tau0=tauY / (d.D_km ** 2 * (d.a / 2.5) ** 2 * np.sqrt(1 - d.e ** 2)))


def yorp_report():
    rng = np.random.default_rng(5); out = []
    for P0 in (6.0, 4.0, 10.0):
        d = tau0_emp(P0); t = d.tau0.values
        bs = [np.median(rng.choice(t, len(t))) for _ in range(10000)]
        if P0 == 6.0:
            out.append(d[["name", "D_km", "a", "e", "obliquity_deg", "upsilon_1e8_rad_d2", "tau0"]].round(3).to_string(index=False))
        out.append(f"P0 = {P0:g} h: median tau0 = {np.median(t):.2f} Myr (68% bootstrap {np.quantile(bs, .16):.2f}-{np.quantile(bs, .84):.2f}); "
                   f"range {t.min():.2f}-{t.max():.2f}; geometric mean {np.exp(np.mean(np.log(t))):.2f}")
    print("\n".join(out)); (ROOT / "results" / "v_blur_yorp.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__" and sys.argv[1] == "yorp":
    yorp_report()
