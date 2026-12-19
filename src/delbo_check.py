"""Targeted re-check of the Delbo et al. 2017 dark primordial family with their sample definition:
pV < 0.12, 2.1 < a < 2.5 au, sin i < 0.3, D > 5 km (their Fig. 1), signal on the INWARD (left) side.
Blind scan over the full grid, then look up the published vertex/slope (a_c=2.366, K=1/0.59 au km).
Variants: with/without V-envelope known-family removal; a_w in {0.021,0.03,0.04,0.056}.
Nulls: C1 global size permutation, C3 jittered-rank local permutation (0.02 au); per-cell local excess vs C3."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs
ROOT = Path(__file__).resolve().parents[1]
NN = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 30
rng = np.random.default_rng(7)
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
CLEAN = "--clean" in sys.argv   # drop Gaia DR4 "Sd" interlopers (dark by WISE, S-like spectrum)
m["kv_fin"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
s = m[(m.a > 2.15) & (m.a < 2.5) & (m.sini < 0.3) & (m.pV < 0.12) & (m.D > 5) & (m.D <= 50)]
if CLEAN:
    s = s[s.cls != "Sd"]  # Delbo 2017 void bounds: 2.15<a, D<50 km (D>50 = candidate planetesimals)
ac = np.arange(2.15, 2.4901, 0.002); K = np.logspace(np.log10(0.3), np.log10(5), 50)
T = dict(ac=2.366, K=1 / 0.59)
out = {}
for lab, cat in (("all", s), ("Vremoved", s[s.kv_fin == 0])):
    for aw, void in ((0.03, False), (0.056, False), (0.03, True), (0.056, True)):
        f = lambda D: vs.scan(cat.a.values, D, ac, K, side="left", mode="aw", aw=aw, da_max=0.4, nmin=10, void=void)
        r = f(cat.D.values)
        msk = (np.abs(ac[:, None] - T["ac"]) < 0.02) & (np.abs(np.log10(K[None, :] / T["K"])) < 0.12)
        Zm = np.where(msk, r["z"], np.nan); i, k = np.unravel_index(np.nanargmax(Zm), Zm.shape)
        g1 = [np.nanmax(f(vs.shuffle_sizes(cat.D.values, rng))["z"]) for _ in range(NN)]
        n3 = [f(vs.shuffle_sizes_jitter(cat.a.values, cat.D.values, rng, 0.02))["z"] for _ in range(NN)]
        g3 = [np.nanmax(z) for z in n3]
        E = vs.local_excess(r, n3); Em = np.where(msk, E, np.nan)
        # global calibration of the local-excess map: leave-one-out over the C3 realisations themselves
        gE = [np.nanmax(vs.local_excess(dict(z=n3[j]), n3[:j] + n3[j+1:])) for j in range(NN)]
        top = vs.peaks(r, zmin=3, top=4, min_sep_logK=0.12)
        rank = 1 + sum(1 for p in top if p[2] > Zm[i, k] + 1e-9)
        d = dict(N=len(cat), aw=aw, void=void, local_excess_at_target=round(float(np.nanmax(Em)), 2),
                 local_excess_global_max=round(float(np.nanmax(E)), 2), localE_null95=round(float(np.quantile(gE, .95)), 2),
                 best=dict(ac=round(ac[i], 3), K=round(K[k], 3), z=round(Zm[i, k], 2),
                 Nin=int(r["Nin"][i, k]), Nout=int(r["Nout"][i, k]), prom=round(vs.prominence(r, i, k), 2)),
                 global_max=round(float(np.nanmax(r["z"])), 2), rank_among_peaks=rank,
                 p_C1=float(np.mean(np.array(g1) >= Zm[i, k])), p_C3=float(np.mean(np.array(g3) >= Zm[i, k])),
                 C1_95=round(float(np.quantile(g1, .95)), 2), C3_95=round(float(np.quantile(g3, .95)), 2),
                 top=[(round(p[0], 3), round(p[1], 3), round(p[2], 2)) for p in top])
        print(lab, d, flush=True); out[f"{lab}_{aw}_{void}"] = d
(ROOT / "results" / "m2" / ("delbo_check_clean.json" if CLEAN else "delbo_check.json")).write_text(json.dumps(out, indent=1, default=float))
