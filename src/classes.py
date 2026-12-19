"""M1: composition classes from Gaia DR4 reflectance spectra + WISE albedo.

Spectral parameters per asteroid (reflectance normalised to the 520/560 nm mean; points with
reflectance_spectrum_flag != 0 dropped; the 360-400 nm points are excluded because of the known
blue-end reddening/flagging in Gaia SSO spectra):
  slope  : linear slope over 480-770 nm, per 100 nm (visible redness)
  band1  : 1 - mean(R890, R930) / mean(R730, R770)  (1-micron band onset; S, V, olivine)
  uv     : R440 / R560                               (UV drop; C-complex Ch/Cgh, S)
  snr    : median reflectance / error over 480-930 nm
Classes (hard labels; thresholds calibrated in calibrate() against census families with catalogued
taxonomy and printed to results/class_calibration.txt):
  C  : pV < split and slope < red_thr        (C/B/Ch...)
  D  : pV < split and slope >= red_thr and band1 < s_thr  (P/D/T, dark red)
  Sd : pV < split, red, with 1-um band -> likely S-type interloper with underestimated albedo
  V  : band1 >= v_thr and pV >= 0.20
  S  : pV >= split and band1 >= s_thr        (S-complex, incl. L/K partially)
  X  : pV >= split and band1 < s_thr         (moderate-albedo X/M/E, also L/K)
  dark / bright : albedo-only labels when no usable spectrum (Tier B)
Output: data/classes.parquet (number, slope, band1, uv, snr, cls_spec, cls)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
WL = np.array([360, 400, 440, 480, 520, 560, 600, 690, 730, 770, 810, 850, 890, 930, 970, 1010.])
PV_SPLIT = 0.12328  # Ferrone 2023 double-Gaussian split; re-fit per region later if needed


def parse_arr(sr):
    return np.array([np.fromstring(x.strip("()"), sep=",") if isinstance(x, str) else np.full(16, np.nan)
                     for x in sr])


def params():
    g = pd.read_csv(ROOT / "data" / "gaia" / "dr4_spectra.csv")
    g = g.drop_duplicates("number_mp")
    R = parse_arr(g.reflectance_spectrum); E = parse_arr(g.reflectance_spectrum_error)
    F = parse_arr(g.reflectance_spectrum_flag)
    R = np.where((F == 0) & np.isfinite(R) & (R > 0), R, np.nan)
    norm = np.nanmean(R[:, [4, 5]], 1)
    Rn = R / norm[:, None]; En = E / norm[:, None]
    vis = (WL >= 480) & (WL <= 770)
    x = (WL[vis] - 550) / 100.0
    Y = Rn[:, vis]
    ok = np.isfinite(Y)
    n = ok.sum(1)
    xm = np.where(ok, x, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        mx = np.nanmean(xm, 1); my = np.nanmean(np.where(ok, Y, np.nan), 1)
        slope = np.nansum((xm - mx[:, None]) * (Y - my[:, None]), 1) / np.nansum((xm - mx[:, None]) ** 2, 1)
        slope[n < 4] = np.nan
        band1 = 1 - np.nanmean(Rn[:, [12, 13]], 1) / np.nanmean(Rn[:, [8, 9]], 1)
        uv = Rn[:, 2]
        snr = np.nanmedian(Rn[:, 3:14] / En[:, 3:14], 1)
    return pd.DataFrame(dict(number=g.number_mp.values.astype("int64"), slope=slope, band1=band1, uv=uv,
                             snr=snr, nspec=g.num_of_spectra.values))


def calibrate(df, m, ft):
    """Median spectral parameters of census-family members, per catalogued family taxonomy."""
    mm = m[m.fin.notna()][["number", "fin", "pV"]].dropna(subset=["number"]).merge(df, on="number")
    mm = mm.merge(ft[["fin", "tax", "name"]], on="fin")
    mm["tax1"] = mm.tax.str.upper().str[0]
    tab = mm[mm.snr > 20].groupby("tax1")[["pV", "slope", "band1", "uv"]].describe(percentiles=[.1, .5, .9])
    return mm, tab


def assign(m, df, red_thr, s_thr, v_thr):
    x = m[["number", "pV"]].merge(df, on="number", how="left")
    good = x.snr > 15
    dark = x.pV < PV_SPLIT; bright = x.pV >= PV_SPLIT
    cls = np.full(len(x), "", dtype=object)
    cls[(dark & ~good).values] = "dark"
    cls[(bright & ~good).values] = "bright"
    cls[(good & dark & (x.slope < red_thr)).values] = "C"
    cls[(good & dark & (x.slope >= red_thr) & (x.band1 < s_thr)).values] = "D"
    # dark by WISE albedo but S-like spectrum (red + 1-um band): likely albedo-underestimated S-type
    # interlopers (cf. Delbo 2017 on (1492) Oppolzer). Excluded from dark-class scans.
    cls[(good & dark & (x.slope >= red_thr) & (x.band1 >= s_thr)).values] = "Sd"
    cls[(good & bright & (x.band1 >= s_thr)).values] = "S"
    cls[(good & bright & (x.band1 < s_thr)).values] = "X"
    cls[(good & (x.band1 >= v_thr) & (x.pV >= 0.20)).values] = "V"
    x["cls"] = cls
    return x


if __name__ == "__main__" and "--build" not in sys.argv:
    sys.path.insert(0, str(Path(__file__).parent))
    from catalog import family_table
    df = params()
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["number", "a", "pV", "fin"])
    m["number"] = m["number"].astype("float").astype("Int64")
    df["number"] = df["number"].astype("Int64")
    ft = family_table()
    mm, tab = calibrate(df, m, ft)
    with pd.option_context("display.width", 250, "display.max_columns", 50):
        txt = tab.round(3).to_string()
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "class_calibration.txt").write_text(txt)
    print(txt)
    df.to_parquet(ROOT / "data" / "gaia_params.parquet")
    print(len(df), "spectra parametrised;", (df.snr > 15).sum(), "with snr>15")


THRESH = dict(red_thr=0.07, s_thr=0.01, v_thr=0.17)   # from results/class_calibration.txt (2026-12-19)


def build():
    sys.path.insert(0, str(Path(__file__).parent))
    from catalog import family_table
    df = pd.read_parquet(ROOT / "data" / "gaia_params.parquet")
    df["number"] = df["number"].astype("Int64")
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["number", "pV", "fin"])
    m["number"] = m["number"].astype("float").astype("Int64")
    x = assign(m, df, **THRESH)
    x["fin"] = m.fin.values
    x[["number", "slope", "band1", "uv", "snr", "cls"]].to_parquet(ROOT / "data" / "classes.parquet")
    # purity on census families with catalogued single-letter taxonomy
    ft = family_table()
    y = x[x.fin.notna() & x.cls.isin(list("CDSXV"))].merge(ft[["fin", "tax"]], on="fin")
    y["t"] = y.tax.str.upper().str[0]
    expect = {"C": "C", "B": "C", "S": "S", "V": "V", "K": "X", "L": "X", "E": "X"}
    y = y[y.t.isin(expect)]
    conf = pd.crosstab(y.t, y.cls, normalize="index").round(3)
    return x, conf


if __name__ == "__main__" and "--build" in sys.argv:
    x, conf = build()
    print(x.cls.value_counts())
    print("row-normalised confusion (catalogued family taxonomy -> our class):\n", conf)
    (ROOT / "results" / "class_confusion.txt").write_text(conf.to_string())
