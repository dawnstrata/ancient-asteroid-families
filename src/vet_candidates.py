"""Vet stage-B candidates (results/candidates_B.csv) against mundane explanations.
Flags (any one -> 'explained'):
  known  : INFORMATION ONLY. Vertex within 0.02 au of a known-family envelope vertex (sin i centre in slab,
           n >= 100) whose V width matches (|log K/K_fam| < 0.3). Checked against random positions, this flag
           fires at the chance rate (loose version 83% real vs 84% random; strict 28% vs 22%), so it is NOT
           used to explain candidates away.
  edge   : vertex within 0.02 au of the job's region boundary (scan edge)
  res    : vertex within 0.015 au of a strong mean-motion resonance (7:2 2.256, 10:3 2.332, 3:1 2.502,
           8:3 2.705, 5:2 2.824, 7:3 2.957, 9:4 3.030, 2:1 3.278): depletion gaps mimic V borders
  unphys : implied age > 4.6 Gyr
  weak   : passes in only one config (n_configs_pass == 1)  [flag only, not 'explained']
Duplicates across class samples of the same region (|da_c|<0.02, |dlogK|<0.3) are grouped into features.
Output: results/candidates_B_vetted.csv, results/features_B.csv
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
import sys; sys.path.insert(0, str(ROOT / "src")); import run_scan as R
C = pd.read_csv(ROOT / "results" / "candidates_B.csv")
env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv")
RES = {"7:2": 2.256, "10:3": 2.332, "3:1": 2.502, "8:3": 2.705, "5:2": 2.824, "7:3": 2.957, "9:4": 3.030, "2:1": 3.278}
out = []
for _, c in C.iterrows():
    s0, s1 = R.SLABS[c.region][c.slab]; a0, a1, _ = R.REGIONS[c.region]
    near = env[(np.abs(env.ac - c.ac) < 0.02) & (env.s0 >= s0 - 0.03) & (env.s0 < s1 + 0.03) & (env.n >= 100)]
    Kf = R.vs.C_to_K(near.C0.where(near.C0.notna(), near.C95), R.CLASS_PV[c.cls])
    near = near[np.abs(np.log10(c.K / Kf)) < 0.3]
    r = min(RES.items(), key=lambda kv: abs(kv[1] - c.ac))
    f = dict(known=";".join(near.name.astype(str)) if len(near) else "",
             edge=min(abs(c.ac - a0), abs(c.ac - a1)) < 0.02,
             res=r[0] if abs(r[1] - c.ac) < 0.015 else "",
             unphys=c.age_gyr > 4.6, weak=c.n_configs_pass == 1)
    f["explained"] = bool(f["edge"] or f["res"] or f["unphys"])
    out.append(f)
V = pd.concat([C, pd.DataFrame(out)], axis=1)
# group into features
V = V.sort_values("z", ascending=False).reset_index(drop=True); V["feature"] = -1; k = 0
for i, c in V.iterrows():
    if V.at[i, "feature"] >= 0:
        continue
    w = (V.region == c.region) & (np.abs(V.ac - c.ac) < 0.02) & (np.abs(np.log10(V.K / c.K)) < 0.3) & (V.feature < 0)
    V.loc[w, "feature"] = k; k += 1
V.to_csv(ROOT / "results" / "candidates_B_vetted.csv", index=False)
F = V.groupby("feature").agg(region=("region", "first"), ac=("ac", "first"), K=("K", "first"), z=("z", "max"),
                             age_gyr=("age_gyr", "first"), samples=("job", lambda j: ",".join(x.split("_", 1)[1] for x in j)),
                             n_samples=("job", "size"), explained=("explained", "any"),
                             why=("known", lambda s: ";".join(sorted(set(x for x in s if x)))),
                             res=("res", "first"), edge=("edge", "any"), unphys=("unphys", "any"),
                             max_cfg_pass=("n_configs_pass", "max"))
F.to_csv(ROOT / "results" / "features_B.csv")
print(f"{len(V)} candidates -> {len(F)} features; explained {F.explained.sum()}; unexplained {(~F.explained).sum()}")
print(V[["known", "edge", "res", "unphys"]].astype(bool).sum().to_string())
print(F[~F.explained].sort_values("z", ascending=False).to_string())
