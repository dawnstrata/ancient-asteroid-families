"""Gaia DR4 published pole solutions (gaiadr4.sso_source pole_lat/long, *2, spin_period,
phot_inversion_flags), fetched 2026-12-19 into data/gaia/dr4_poles/ (55,539 rows, 10 MB).
load_dr4_spins(): one row per numbered asteroid with signed beta = pole_lat * sign(spin_period)
(DR4 stores pole_lat >= 0 and encodes the rotation sense in the sign of the period), flags, period.
Validation (__main__): sign agreement with the independent Durech DR3/Lowell/ATLAS poles.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
ROOT = Path(__file__).resolve().parents[1]


def raw():
    d = pd.concat([pd.read_csv(f) for f in sorted((ROOT / "data" / "gaia" / "dr4_poles").glob("*.csv"))])
    return d[d.number_mp > 0]


def load_dr4_spins(flags_ok=(0,), consistent=True):
    d = raw()
    if flags_ok is not None:
        d = d[d.phot_inversion_flags.isin(flags_ok)]
    # DR4 convention (found 2026-12-19): pole_lat >= 0 always; the rotation sense is the SIGN OF
    # spin_period (negative = the angular-momentum pole is the antipode).  Signed beta below.
    d = d.rename(columns={"number_mp": "number"})
    d["beta"] = d.pole_lat * np.sign(d.spin_period)
    d["beta2"] = d.pole_lat2 * np.sign(d.spin_period)
    return d


if __name__ == "__main__":
    import delbo_spin as DS
    d = raw()
    print(f"DR4 numbered with pole: {len(d)}; flag counts: {d.phot_inversion_flags.value_counts().head(6).to_dict()}")
    print(f"pole_lat < 0: {np.mean(d.pole_lat < 0):.3f};  spin_period < 0: {np.mean(d.spin_period < 0):.3f};  "
          f"pole_lat_error unique values (first 5): {np.unique(d.pole_lat_error.round(2))[:5]}")
    print(f"P(period<0 | lat<0) = {np.mean(d.spin_period[d.pole_lat < 0] < 0):.2f}; P(period<0 | lat>0) = {np.mean(d.spin_period[d.pole_lat > 0] < 0):.2f}")
    print(f"has 2nd solution: {d.pole_lat2.notna().mean():.2f}; of those sign-consistent: {(np.sign(d.pole_lat2) == np.sign(d.pole_lat))[d.pole_lat2.notna()].mean():.2f}")
    print("abs(pole_lat) quantiles:", np.quantile(np.abs(d.pole_lat), [.1, .25, .5, .75, .9]).round(1))
    du = DS.load_spins()
    for flags, lab in [((0,), "flag 0"), (None, "all flags")]:
        g = load_dr4_spins(flags).merge(du, on="number", suffixes=("_dr4", "_dur"))
        for cut in (0, 15, 30, 45):
            h = g[(np.abs(g.beta_dr4) >= cut) & (np.abs(g.beta_dur) >= cut)]
            print(f"{lab:9s} |beta|>={cut:2d}: overlap {len(h):4d}; sign agreement {np.mean(np.sign(h.beta_dr4) == np.sign(h.beta_dur)):.3f}; "
                  f"median |dbeta| {np.median(np.abs(h.beta_dr4 - h.beta_dur)):.1f} deg")
    g = load_dr4_spins(None).merge(du, on="number", suffixes=("_dr4", "_dur"))
    for f, h in g.groupby("phot_inversion_flags"):
        if len(h) >= 20:
            print(f"   flag {f:3d}: overlap {len(h):4d}, sign agreement {np.mean(np.sign(h.beta_dr4) == np.sign(h.beta_dur)):.3f}")
    # Gaia DR3-based Durech poles share photometry with DR4 (not independent): split by source
    src = {}
    for f, cols in [("J_A_A_675_A24.tsv", ("beta1", "beta2")), ("J_A_A_631_A2.tsv", ("ELAT1", "ELAT2")), ("J_A_A_643_A59.tsv", ("beta1", "beta2"))]:
        x = DS.read_vizier(ROOT / "data" / "spins" / f); x["number"] = pd.to_numeric(x.Number, errors="coerce")
        x["b"] = pd.concat([pd.to_numeric(x[c], errors="coerce") for c in cols], axis=1).mean(1)
        h = load_dr4_spins((0,)).merge(x[["number", "b"]].dropna(), on="number")
        h = h[(np.abs(h.beta) >= 15) & (np.abs(h.b) >= 15)]
        print(f"flag 0 vs {f[:13]} only (|beta|>=15): overlap {len(h)}, sign agreement {np.mean(np.sign(h.beta) == np.sign(h.b)):.3f}")
