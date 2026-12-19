"""Delbo tests 2+3 — targeted (single-hypothesis) test of Delbo et al. 2017 at their published V,
on the WISE sample and on a sample extended to smaller bodies with Gaia DR4 spectra + H.

PRE-REGISTERED (2026-12-19, before running):
  Hypothesis : a_c = 2.366 au, K = 1.69 au km, inward (left) leg, a_w = 0.056 au lobes, D <= 50 km.
  Region     : 2.15 < a < 2.50, sin i < 0.30.
  Samples    : W5  = WISE dark (pV < 0.12, Gaia class != Sd), 5 < D <= 50        (Delbo-like)
               W3  = same, 3 < D <= 50
               HX3 = W3 + bodies WITHOUT WISE whose Gaia DR4 spectrum is dark-like
                     (snr > 8, band1 < 0.02, slope < 0; 88% dark purity, ~30% completeness among
                     WISE-calibrated spectra), D from H with pV = 0.06, 3 < D <= 50
  Statistics : primary z_void (Poisson lower tail of bodies beyond the V border, i.e. the empty
               region), secondary z_border (exact binomial inner-lobe vs outer-lobe), both from vshape.scan.
  Nulls      : N1 size permutation (1000) -> local p of z at the hypothesis.
               N2 POSITION null: the same statistic, same K, at every trial vertex 2.22 <= a_c' <= 2.48
                  (step 0.002) farther than 0.03 au from 2.366 and from the dark-family vertices
                  Polana 2.42 and Eulalia 2.49 -> fraction of positions with z >= observed.  This
                  keeps the real belt structure (nu6 edge, resonances, sampling) that N1 destroys.
               N3 composition control: the same statistic at 2.366 for BRIGHT bodies (pV >= 0.12) with
                  K scaled for albedo (K ∝ pV^-1/2 at fixed age: 1.69*sqrt(0.06/0.25) = 0.83).
                  NOTE: Ferrone+ 2023 report a bright ancient family at a_c ~ 2.369, so this is not a
                  clean null; reported for context only.
  Not done   : full dynamical simulation of a synthetic inner belt (beyond scope); N2 is the proxy.
Output: results/delbo/targeted.json, results/delbo/targeted.txt
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "delbo"; OUT.mkdir(parents=True, exist_ok=True)
AC, K0, AW = 2.366, 1.69, 0.056
NPERM = 1000
rng = np.random.default_rng(2017)

m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "H", "D", "pV", "number"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
g = pd.read_parquet(ROOT / "data" / "gaia_params.parquet")[["number", "slope", "band1", "snr"]]
m = m.merge(g, on="number", how="left")
reg = m[(m.a > 2.15) & (m.a < 2.50) & (m.sini < 0.30)].copy()
wdark = reg[(reg.pV < 0.12) & (reg.cls != "Sd")]
gx = reg[reg.D.isna() & (reg.snr > 8) & (reg.band1 < 0.02) & (reg.slope < 0)].copy()
gx["D"] = 1329 / np.sqrt(0.06) * 10 ** (-gx.H / 5)
bright = reg[reg.pV >= 0.12]
S = {"W5": wdark[(wdark.D > 5) & (wdark.D <= 50)],
     "W3": wdark[(wdark.D > 3) & (wdark.D <= 50)],
     "HX3": pd.concat([wdark, gx])[lambda d: (d.D > 3) & (d.D <= 50)],
     "bright_N3": bright[(bright.D > 3) & (bright.D <= 50)]}
GRID = np.round(np.arange(2.22, 2.4801, 0.002), 4)
excl = lambda x: min(abs(x - 2.366), abs(x - 2.42), abs(x - 2.49)) <= 0.03


def stat(a, D, ac, K):
    r = vs.scan(a, D, np.atleast_1d(ac), np.array([K]), side="left", mode="aw", aw=AW, da_max=0.4,
                nmin=5, void=True, Dmax=50)
    return r["z_void"][:, 0], r["z"][:, 0], r["Nin"][:, 0], r["Nout"][:, 0], r["B_out"][:, 0]


res, lines = {}, []
for lab, s in S.items():
    K = K0 if lab != "bright_N3" else K0 * np.sqrt(0.06 / 0.25)
    a, D = s.a.values, s.D.values
    zv, zb, nin, nout, bout = stat(a, D, [AC], K)
    zv, zb = float(zv[0]), float(zb[0])
    pv = [stat(a, rng.permutation(D), [AC], K) for _ in range(NPERM)]
    p1v = float(np.mean([np.nan_to_num(x[0][0], nan=-9) >= zv for x in pv]))
    p1b = float(np.mean([np.nan_to_num(x[1][0], nan=-9) >= zb for x in pv]))
    grid = np.array([x for x in GRID if not excl(x)])
    gv, gb, *_ = stat(a, D, grid, K)
    p2v = float(np.mean(np.nan_to_num(gv, nan=-9) >= zv)); p2b = float(np.mean(np.nan_to_num(gb, nan=-9) >= zb))
    res[lab] = dict(N=len(s), K=round(K, 3), z_void=round(zv, 2), z_border=round(zb, 2), N_in=int(nin[0]),
                    N_out=int(nout[0]), B_out=round(float(bout[0]), 2), p_perm_void=p1v, p_perm_border=p1b,
                    p_position_void=p2v, p_position_border=p2b, n_positions=len(grid),
                    position_z_void_q95=round(float(np.nanquantile(gv, .95)), 2))
    l = f"{lab:10s} " + " ".join(f"{k}={v}" for k, v in res[lab].items()); print(l, flush=True); lines.append(l)
(OUT / "targeted.json").write_text(json.dumps(res, indent=1))
(OUT / "targeted.txt").write_text("\n".join(lines) + "\n")
