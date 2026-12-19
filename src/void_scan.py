"""Blind void scan (Delbo-type ancient-family signature): for every (a_c, K) and side, the number of
bodies beyond the V border (D in (K/|da|, Dmax]) vs its size-permutation expectation; z_void = Poisson
lower-tail significance (requires >= 5 bodies in the a_w lobe just inside the border and expectation >= 2).
Look-elsewhere: global max z_void over the scan in NN size-permuted catalogues.
Run on the Delbo 2017 sample (dark, 2.15<a<2.5, sin i<0.3, 5<D<=50) with and without Gaia 'Sd' cleaning,
and on the Ferrone 2023 sample (bright, pV>=0.123, Gaia 'Sd' irrelevant) for comparison."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); import vshape as vs
ROOT = Path(__file__).resolve().parents[1]
NN = int(sys.argv[1]) if len(sys.argv) > 1 else 100
rng = np.random.default_rng(13)
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
base = m[(m.a > 2.15) & (m.a < 2.5) & (m.sini < 0.3) & (m.D > 5) & (m.D <= 50)]
ac = np.arange(2.16, 2.4901, 0.002); K = np.logspace(np.log10(0.3), np.log10(5), 50)
samples = {"dark_albedo": (base[base.pV < 0.12], (2.366, 1 / 0.59)),
           "dark_gaia_clean": (base[(base.pV < 0.12) & (base.cls != "Sd")], (2.366, 1 / 0.59)),
           "bright": (base[base.pV >= 0.12328], (2.369, 1 / 0.73))}
out = {}
for lab, (s, T) in samples.items():
    for aw in (0.03, 0.056):
        f = lambda D: {sd: vs.scan(s.a.values, D, ac, K, side=sd, mode="aw", aw=aw, da_max=0.4, nmin=5, void=True)
                       for sd in ("left", "right")}
        gm = lambda r: max(np.nanmax(r[sd]["z_void"]) for sd in r)
        r = f(s.D.values)
        g = np.array([gm(f(rng.permutation(s.D.values))) for _ in range(NN)])
        msk = (np.abs(ac[:, None] - T[0]) < 0.02) & (np.abs(np.log10(K[None, :] / T[1])) < 0.12)
        best = None
        for sd in r:
            Zm = np.where(msk, r[sd]["z_void"], np.nan)
            if np.isfinite(Zm).any():
                i, k = np.unravel_index(np.nanargmax(Zm), Zm.shape)
                if best is None or Zm[i, k] > best["z"]:
                    best = dict(side=sd, ac=round(ac[i], 3), K=round(K[k], 3), z=round(float(Zm[i, k]), 2),
                                Nin=int(r[sd]["Nin"][i, k]), Nout=int(r[sd]["Nout"][i, k]),
                                Bout=round(float(r[sd]["B_out"][i, k]), 2))
        tops = []
        for sd in r:
            tops += [(sd,) + tuple(round(float(x), 3) for x in p[:3]) for p in vs.peaks(r[sd], zmin=2.5, top=5, key="z_void")]
        tops = sorted(tops, key=lambda t: -t[3])[:6]
        zt = best["z"] if best else -np.inf
        out[f"{lab}_{aw}"] = dict(N=len(s), target=best, global_max=round(gm(r), 2), null95=round(float(np.quantile(g, .95)), 2),
                                  p_global_target=float(np.mean(g >= zt)), p_global_max=float(np.mean(g >= gm(r))), top=tops)
        print(lab, aw, out[f"{lab}_{aw}"], flush=True)
(ROOT / "results" / "m2" / "void_scan.json").write_text(json.dumps(out, indent=1, default=float))
