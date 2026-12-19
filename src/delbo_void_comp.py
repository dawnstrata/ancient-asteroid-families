"""Delbo 2017 void count, albedo-only vs composition-cleaned dark sample (Gaia DR4 'Sd' interlopers
removed). Null = size permutation within the sample (and jittered-rank local, 0.05 au)."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); import vshape as vs
ROOT = Path(__file__).resolve().parents[1]
m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV"])
m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
s0 = m[(m.a > 2.15) & (m.a < 2.5) & (m.sini < 0.3) & (m.pV < 0.12) & (m.D > 5) & (m.D <= 50)]
K, ac = 1 / 0.59, 2.366
rng = np.random.default_rng(5); res = {}
for lab, s in (("albedo_only", s0), ("gaia_cleaned", s0[s0.cls != "Sd"]), ("gaia_C_only", s0[s0.cls == "C"])):
    a, D = s.a.values, s.D.values
    nv = lambda D_: int(((a < ac - K / D_) & (D_ > 8)).sum())
    obs = nv(D); g = np.array([nv(rng.permutation(D)) for _ in range(20000)])
    gj = np.array([nv(vs.shuffle_sizes_jitter(a, D, rng, 0.05)) for _ in range(5000)])
    res[lab] = dict(N=len(s), n_Sd=int((s.cls == "Sd").sum()), void_obs=obs, perm_mean=float(g.mean()),
                    P_perm=float((g <= obs).mean()), jitter_mean=float(gj.mean()), P_jitter=float((gj <= obs).mean()))
    print(lab, res[lab])
(ROOT / "results" / "m2" / "delbo_void_comp.json").write_text(json.dumps(res, indent=1))
