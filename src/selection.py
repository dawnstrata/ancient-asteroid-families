"""Selection function: fraction of proper-element-catalogue objects that have a WISE diameter
(SBDB) and that have a usable Gaia DR4 spectrum (snr > 15), in bins of H and proper a.
H is ~complete to H ~ 17-18 belt-wide, so S(H, a) = N_with / N_all estimates survey completeness.
For each region we report H80 = faintest H bin with S >= 0.8 (WISE) and H50 (Gaia), and the
corresponding D_min for a class albedo: D = 1329/sqrt(pV) 10^(-H/5).
Output: results/selection.csv, results/selection_dmin.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REGIONS = {"inner": (2.15, 2.50), "middle": (2.50, 2.82), "pristine": (2.82, 2.96), "outer": (2.96, 3.30)}
CLASS_PV = {"C": 0.06, "D": 0.06, "dark": 0.06, "S": 0.25, "X": 0.20, "V": 0.35, "bright": 0.22}

if __name__ == "__main__":
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "H", "D"])
    c = pd.read_parquet(ROOT / "data" / "classes.parquet", columns=["snr"])
    m["wise"] = m.D.notna(); m["gaia"] = c.snr.values > 15
    Hb = np.arange(8, 19.01, 0.5)
    rows, dm = [], []
    for reg, (a0, a1) in REGIONS.items():
        r = m[(m.a > a0) & (m.a < a1)]
        h = pd.cut(r.H, Hb)
        g = r.groupby(h, observed=False)[["wise", "gaia"]].mean()
        g["n"] = r.groupby(h, observed=False).size()
        g["region"] = reg; g["H"] = [iv.mid for iv in g.index]
        rows.append(g.reset_index(drop=True))
        for key, thr in (("wise", 0.8), ("gaia", 0.5)):
            ok = g[(g[key] >= thr) & (g.n >= 20)]
            Hc = float(ok.H.max() + 0.25) if len(ok) else np.nan
            for cls, pv in CLASS_PV.items():
                dm.append(dict(region=reg, survey=key, thr=thr, H_lim=Hc, cls=cls,
                               Dmin=round(1329 / np.sqrt(pv) * 10 ** (-Hc / 5), 2)))
    S = pd.concat(rows); S.to_csv(ROOT / "results" / "selection.csv", index=False)
    dm = pd.DataFrame(dm); dm.to_csv(ROOT / "results" / "selection_dmin.csv", index=False)
    print(S.pivot(index="H", columns="region", values="wise").round(2).to_string())
    print(dm.pivot_table(index=["region", "survey"], columns="cls", values="Dmin").to_string())
