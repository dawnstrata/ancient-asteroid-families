"""Idea 1 — do surviving planetesimals spin prograde?

Physics: bodies that formed big by pebble accretion / streaming-instability collapse are predicted to
spin prograde (e.g. Johansen & Lacerda 2010 [recalled]).  YORP and Yarkovsky erase this for small
bodies; collisions randomise the spins of fragments.  So: large NON-family bodies (candidate surviving
planetesimals) should show a prograde excess that family fragments of the same size do not.

PRE-REGISTERED (2026-12-19, before running):
  Spins  : src/delbo_spin.load_spins (Durech DR3 + Lowell + ATLAS), consistent sign, |beta| >= 15 deg.
           Prograde = beta > 0 (pole ecliptic latitude; exact obliquity needs osculating Omega, i, which
           we lack; for sin i < 0.2 the sign of beta equals the obliquity sense whenever |beta| > i).
  Region : 2.1 < a < 3.3, WISE D.
  Groups : PL     = not a census member (fin NaN) AND outside every known V envelope (kv == 0)
                    -> candidate surviving planetesimals (at large D)
           PARENT = the largest member of each census family (an original body, cratered or shattered)
           FRAG   = census members that are not the parent (collisional fragments)
  D bins : 10-20, 20-35, 35-50, 50-100, >= 100 km.
  H1     : PL with D >= 50 km are prograde-dominated: one-sided binomial against 0.5.
  H2     : PL (D >= 50) more prograde than FRAG of D >= 35 km (one-sided Fisher).
  H3     : within PL, the prograde fraction rises with D (logistic regression on log10 D, one-sided).
  Sensitivity: |beta| >= 25; sin i < 0.15 only; each spin catalogue separately (inversion-method bias).
  Caveat known beforehand: large-asteroid prograde excess has been reported before (e.g. Kryszczynska
  et al. 2007; Hanus et al. 2011 [both recalled]); what is new here is the family-cleaned planetesimal
  sample against fragments of the same size.
Output: results/prograde_planetesimals.txt
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS

ROOT = Path(__file__).resolve().parents[1]
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s); out.append(s)

m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "number", "fin"])
m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
m = m[(m.a > 2.1) & (m.a < 3.3) & m.D.notna()]
parent_idx = m[m.fin.notna()].groupby("fin").D.idxmax()
m["grp"] = np.where(m.fin.isna() & (m.kv == 0), "PL", np.where(m.fin.notna(), "FRAG", "other"))
m.loc[parent_idx.values, "grp"] = "PARENT"


def spins_by_source():
    """beta per asteroid per source catalogue (for the inversion-bias check)."""
    out = {}
    for f, cols in [("J_A_A_675_A24.tsv", ("beta1", "beta2")), ("J_A_A_631_A2.tsv", ("ELAT1", "ELAT2")),
                    ("J_A_A_643_A59.tsv", ("beta1", "beta2"))]:
        d = DS.read_vizier(ROOT / "data" / "spins" / f)
        d["number"] = pd.to_numeric(d.Number, errors="coerce")
        b = pd.concat([pd.to_numeric(d[c], errors="coerce") for c in cols], axis=1).mean(1)
        out[f[:13]] = pd.DataFrame(dict(number=d.number, beta=b)).dropna()
    import dr4_spins
    g = dr4_spins.load_dr4_spins((0, 16, 64)); out["gaia_dr4"] = g[["number", "beta"]].dropna()
    return out


def table(x, bcut, label):
    x = x[np.abs(x.beta) >= bcut]
    P(f"\n--- {label}: |beta| >= {bcut} ---")
    bins = [10, 20, 35, 50, 100, 1e4]
    for g in ("PL", "PARENT", "FRAG"):
        y = x[x.grp == g]; cells = []
        for lo, hi in zip(bins[:-1], bins[1:]):
            z = y[(y.D >= lo) & (y.D < hi)]
            cells.append(f"{int(lo)}-{int(hi) if hi < 1e4 else '':>3}: {DS.frac(z.beta > 0)}")
        P(f"  {g:6s} prograde " + " | ".join(cells))
    pl = x[(x.grp == "PL") & (x.D >= 50)]; fr = x[(x.grp == "FRAG") & (x.D >= 35)]
    k, n = int((pl.beta > 0).sum()), len(pl)
    if n:
        P(f"  H1 PL D>=50: {k}/{n} = {k/n:.2f} prograde; binomial one-sided p = {stats.binomtest(k, n, 0.5, 'greater').pvalue:.3g}")
    if n and len(fr):
        t = [[k, n - k], [int((fr.beta > 0).sum()), int((fr.beta <= 0).sum())]]
        P(f"  H2 PL D>=50 vs FRAG D>=35 ({t[1][0]}/{len(fr)} = {t[1][0]/len(fr):.2f}): Fisher one-sided p = {stats.fisher_exact(t, 'greater')[1]:.3g}")
    pl = x[(x.grp == "PL") & (x.D >= 10)]
    if len(pl) > 30:
        X = np.log10(pl.D.values); Y = (pl.beta.values > 0).astype(float)
        # logistic regression by Newton iterations (no extra dependency)
        w = np.zeros(2); A = np.column_stack([np.ones_like(X), X])
        for _ in range(50):
            p = 1 / (1 + np.exp(-A @ w)); W = p * (1 - p)
            H = A.T @ (A * W[:, None]); w += np.linalg.solve(H, A.T @ (Y - p))
        se = np.sqrt(np.diag(np.linalg.inv(H)))
        P(f"  H3 PL D>=10 (N={len(pl)}): slope of logit(prograde) per dex D = {w[1]:+.2f} ± {se[1]:.2f}; one-sided p = {stats.norm.sf(w[1]/se[1]):.3g}")


if __name__ == "__main__":
    sp = DS.load_spins()
    x = m.merge(sp, on="number")
    P(f"bodies with spins: {len(x)}; groups: {x.grp.value_counts().to_dict()}")
    table(x, 15, "PRIMARY")
    table(x, 25, "sensitivity")
    table(x[x.sini < 0.15], 15, "sensitivity, sin i < 0.15")
    for src, d in spins_by_source().items():
        table(m.merge(d, on="number"), 15, f"source {src} only")
    (ROOT / "results" / "prograde_planetesimals.txt").write_text("\n".join(out) + "\n")
