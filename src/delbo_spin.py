"""Delbo test 1 — spin sense of the claimed ancient inner-belt family (Delbo et al. 2017).

Physics: the diurnal Yarkovsky drift is da/dt ∝ cos(obliquity).  Members that drifted INWARD from the
vertex a_c are retrograde (pole ecliptic latitude beta < 0 for low-inclination orbits); members that
drifted outward are prograde.  The sign of beta is robust to the usual lambda +-180 mirror ambiguity.

Spin data (VizieR, Harvard mirror): Durech & Hanus 2023 Gaia DR3 (J/A+A/675/A24),
Durech et al. 2019 Lowell (J/A+A/631/A2), Durech et al. 2020 ATLAS (J/A+A/643/A59).
Per asteroid: beta = mean of available model latitudes over all catalogues; dropped if the sign is
inconsistent between models/catalogues.

PRE-REGISTERED (written before looking at any spin result, 2026-12-19):
  sample   : 2.15 < a < 2.50 au, sin i < 0.30, 3 < D <= 50 km, |beta| >= 15 deg (sensitivity: all |beta|)
  dark     : pV < 0.12 and Gaia class != Sd;  bright: pV >= 0.12
  Delbo V  : a_c = 2.366, K = 1.69 au km (K_F = 0.59 /au /km, Delbo's fit to their own sample)
  P0 (positive control, validates data + method): members of catalogued families (Nesvorny census),
       inward side (a < a_c of the family's envelope vertex) vs outward side.  Expect
       f_retro(inward) >> f_retro(outward).  If this fails, the test has no power and we stop.
  H1 (Delbo)  : non-family (outside every known-family V envelope) DARK bodies with a < 2.366 and inside
       Delbo's V (|a - 2.366| D <= K) are retrograde-dominated: f_retro > 0.5, and higher than
       (C1) non-family BRIGHT bodies in the same a range and u range (same resonance sculpting, no
       dark family).  One-sided Fisher exact test, dark vs bright.  Also binomial vs 0.5.
  H1b       : within that dark set, f_retro increases with u/K (bodies near the V border drifted most).
  Caveat (known before looking): near the nu6 inner edge, retrograde bodies are preferentially removed
       and near the 3:1 at 2.5 au prograde ones are, which by itself biases the background; the
       bright control sees the same sculpting, so H1 is the dark-minus-bright difference.
Output: results/delbo/spin_test.txt, results/delbo/spin_sample.csv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "delbo"; OUT.mkdir(parents=True, exist_ok=True)
AC, KD = 2.366, 1.69
lines = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)


def read_vizier(f):
    rows = [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and not l.startswith("#")]
    hdr = rows[0]; body = [r for r in rows[3:] if len(r) == len(hdr)]
    return pd.DataFrame(body, columns=hdr)


def load_spins(source=None):
    """Spin poles, one row per asteroid: mean beta over all solutions, kept only if every solution has
    the same sign.  source = 'durech' (Durech DR3 + Lowell + ATLAS; used until 2026-12-19) or
    'combined' (+ Gaia DR4 published poles, flags 0/16/64; DEFAULT from 2026-12-19).  Override with the
    environment variable SPINS."""
    import os
    source = source or os.environ.get("SPINS", "combined")
    out = []
    for f, cols in [("J_A_A_675_A24.tsv", ("beta1", "beta2")), ("J_A_A_631_A2.tsv", ("ELAT1", "ELAT2")),
                    ("J_A_A_643_A59.tsv", ("beta1", "beta2"))]:
        d = read_vizier(ROOT / "data" / "spins" / f)
        d["number"] = pd.to_numeric(d.Number, errors="coerce")
        for c in cols:
            d[c] = pd.to_numeric(d[c], errors="coerce")
        out.append(d[["number", cols[0], cols[1]]].rename(columns={cols[0]: "b1", cols[1]: "b2"}).assign(src=f[:13]))
    if source == "combined":
        import dr4_spins
        g = dr4_spins.load_dr4_spins((0, 16, 64))
        out.append(g[["number", "beta", "beta2"]].rename(columns={"beta": "b1", "beta2": "b2"}).assign(src="gaia_dr4"))
    elif source != "durech":
        raise ValueError(source)
    s = pd.concat(out).dropna(subset=["number"])
    s = s.melt(id_vars=["number", "src"], value_vars=["b1", "b2"], value_name="beta").dropna(subset=["beta"])
    g = s.groupby("number").beta
    sp = pd.DataFrame(dict(beta=g.mean(), consistent=g.apply(lambda b: (np.sign(b) == np.sign(b.iloc[0])).all()),
                           nsol=g.size()))
    return sp[sp.consistent].reset_index()


def frac(x):
    return f"{x.mean():.2f} ({int(x.sum())}/{len(x)})" if len(x) else "n/a"


if __name__ == "__main__":
    sp = load_spins()
    P(f"spin solutions with a consistent pole-latitude sign: {len(sp)}")
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV", "number", "fin"])
    m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
    m["kv_fin"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
    m = m.merge(sp, on="number", how="inner")
    m["retro"] = m.beta < 0
    P(f"matched to proper-element catalogue: {len(m)}")

    for bcut in (15, 0):
        P(f"\n======== |beta| >= {bcut} deg ========")
        mm = m[np.abs(m.beta) >= bcut]
        # ---- P0: known families, inward vs outward of the envelope vertex
        env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv").set_index("fin")
        fam = mm[mm.fin.notna() & mm.fin.isin(env.index)].copy()
        fam["ac"] = env.loc[fam.fin.astype(int), "ac"].values
        fam = fam[np.abs(fam.a - fam.ac) > 0.01]
        inw, outw = fam[fam.a < fam.ac], fam[fam.a > fam.ac]
        tab = [[inw.retro.sum(), (~inw.retro).sum()], [outw.retro.sum(), (~outw.retro).sum()]]
        P(f"P0 known families: f_retro inward {frac(inw.retro)}  outward {frac(outw.retro)}  "
          f"Fisher one-sided p = {stats.fisher_exact(tab, 'greater')[1]:.2g}")
        # ---- H1
        s = mm[(mm.a > 2.15) & (mm.a < 2.50) & (mm.sini < 0.30) & (mm.D > 3) & (mm.D <= 50) & (mm.kv_fin == 0)].copy()
        s["dark"] = (s.pV < 0.12) & (s.cls != "Sd"); s["bright"] = s.pV >= 0.12
        s["u"] = np.abs(s.a - AC) * s.D
        inV = (s.a < AC) & (s.u <= KD)
        d, b = s[inV & s.dark], s[inV & s.bright]
        P(f"H1 non-family, a<{AC}, inside Delbo V:  dark f_retro {frac(d.retro)}   bright {frac(b.retro)}")
        if len(d) and len(b):
            tab = [[d.retro.sum(), (~d.retro).sum()], [b.retro.sum(), (~b.retro).sum()]]
            P(f"   Fisher one-sided (dark more retrograde) p = {stats.fisher_exact(tab, 'greater')[1]:.3g};  "
              f"binomial dark vs 0.5 (one-sided) p = {stats.binomtest(int(d.retro.sum()), len(d), 0.5, 'greater').pvalue:.3g}")
        for lo, hi in [(0, 0.5), (0.5, 1.0)]:
            w = (d.u / KD >= lo) & (d.u / KD < hi) if hi < 1 else (d.u / KD >= lo)
            wb = (b.u / KD >= lo) & (b.u / KD < hi) if hi < 1 else (b.u / KD >= lo)
            P(f"   H1b u/K in [{lo},{hi}]: dark {frac(d.retro[w])}   bright {frac(b.retro[wb])}")
        # descriptive: same for a > a_c (outward side; Delbo report no outward leg)
        d2, b2 = s[(s.a > AC) & (s.u <= KD) & s.dark], s[(s.a > AC) & (s.u <= KD) & s.bright]
        P(f"   (descriptive) a>{AC} inside V: dark f_retro {frac(d2.retro)}  bright {frac(b2.retro)}")
        if bcut == 15:
            s[inV].to_csv(OUT / "spin_sample.csv", index=False)
    (OUT / "spin_test.txt").write_text("\n".join(lines) + "\n")
