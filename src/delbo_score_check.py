"""Delbo/Bolin/Ferrone score S = N_in^2 / N_out (N_out -> N_out+1 to avoid division by zero) on the
Delbo 2017 sample (dark pV<0.12, 2.15<a<2.5, sin i<0.3, 5<D<=50 km), left (inward) side, a_w lobes,
calibrated by the global max of S over the scan in size-permuted catalogues (equivalent to their
a-shuffle).  Purpose: decide whether our non-recovery is due to our binomial statistic or the data."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs
ROOT = Path(__file__).resolve().parents[1]
NN = int(sys.argv[1]) if len(sys.argv) > 1 else 200
rng = np.random.default_rng(11)
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV"])
s = m[(m.a > 2.15) & (m.a < 2.5) & (m.sini < 0.3) & (m.pV < 0.12) & (m.D > 5) & (m.D <= 50)]
ac = np.arange(2.15, 2.4901, 0.002); K = np.logspace(np.log10(0.5), np.log10(5), 50)
T = (2.366, 1 / 0.59)
msk = (np.abs(ac[:, None] - T[0]) < 0.02) & (np.abs(np.log10(K[None, :] / T[1])) < 0.12)
out = {}
for aw in (0.021, 0.03, 0.04, 0.056):
    def S(D, side="left"):
        r = vs.scan(s.a.values, D, ac, K, side=side, mode="aw", aw=aw, da_max=0.4, nmin=1)
        return r["Nin"] ** 2 / (r["Nout"] + 1.0)
    Sr = S(s.D.values)
    St = float(np.nanmax(np.where(msk, Sr, np.nan)))
    i, k = np.unravel_index(np.nanargmax(Sr), Sr.shape)
    g = np.array([np.nanmax(S(vs.shuffle_sizes(s.D.values, rng))) for _ in range(NN)])
    # local: same cell region, shuffled
    gl = np.array([np.nanmax(np.where(msk, S(vs.shuffle_sizes(s.D.values, rng)), np.nan)) for _ in range(NN)])
    out[aw] = dict(S_target=St, S_global_max=float(Sr[i, k]), argmax=(round(ac[i], 3), round(K[k], 3)),
                   p_global=float(np.mean(g >= St)), p_local=float(np.mean(gl >= St)), N=len(s))
    print(aw, out[aw], flush=True)
(ROOT / "results" / "m2" / "delbo_score_check.json").write_text(json.dumps({str(k): v for k, v in out.items()}, indent=1, default=float))
