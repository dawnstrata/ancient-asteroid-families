"""M3 validation: known-family recovery in the stage-A blind scans.

For every finished stage-A job and every census family with >= NMIN members in that job's sample:
  reference V = filter run on the family's members only (configs aw03 and frac, both sides) -> (ac_ref, K_ref)
  blind z     = max over configs/sides of the stage-A map within |da_c| < 0.02 au, |log K/K_ref| < 0.2
  recovered   = blind z >= that config's 95% global-max threshold from the size-permuted catalogues
Output: results/recovery_table_A.csv and a summary printout.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs, run_scan as R
from catalog import family_table

ROOT = Path(__file__).resolve().parents[1]
NMIN = 30
ft = family_table().set_index("fin")
rows = []
for fj in sorted((ROOT / "results" / "scan" / "A").glob("A_*.json")):
    info = json.loads(fj.read_text())
    if info.get("status") != "done":
        continue
    job = info["job"]; s, _ = R.sample(job)
    Z = np.load(fj.with_suffix(".npz")); ac, K = Z["ac"], Z["K"]
    for fin, n in s.fin.dropna().astype(int).value_counts().items():
        if n < NMIN:
            continue
        mem = s[s.fin == fin]
        best_ref = None
        for cfg in ("aw03", "frac"):
            r = vs.scan(mem.a.values, mem.D.values, ac, K, side="both", da_max=R.DAMAX, nmin=10, **R.CONFIGS[cfg])
            if np.isfinite(r["z"]).any():
                i, k = np.unravel_index(np.nanargmax(r["z"]), r["z"].shape)
                if best_ref is None or r["z"][i, k] > best_ref[2]:
                    best_ref = (ac[i], K[k], r["z"][i, k], cfg)
        if best_ref is None:
            continue
        acr, Kr = best_ref[0], best_ref[1]
        box = (np.abs(ac[:, None] - acr) < 0.02) & (np.abs(np.log10(K[None, :] / Kr)) < 0.2)
        zb, cb, rec = -np.inf, None, False
        for cfg in R.CONFIGS:
            thr = info["results"][cfg]["thr95"]
            for sd in R.SIDES:
                zz = np.where(box, Z[f"{cfg}_{sd}"], np.nan)
                if np.isfinite(zz).any() and np.nanmax(zz) > zb:
                    zb, cb = float(np.nanmax(zz)), f"{cfg}_{sd}"
                if np.isfinite(zz).any() and np.nanmax(zz) >= thr:
                    rec = True
        row = ft.loc[fin] if fin in ft.index else None
        rows.append(dict(job=job["name"], cls=job["cls"], region=job["region"], slab=job["slab"], fin=fin,
                         name=row["name"] if row is not None else "?", tax_cat=row["tax"] if row is not None else "?",
                         age_cat=row["age"] if row is not None else np.nan, n_in_sample=int(n), frac_of_sample=round(n / len(s), 3),
                         ac_ref=round(float(acr), 3), K_ref=round(float(Kr), 3), z_ref=round(float(best_ref[2]), 2),
                         z_blind=round(zb, 2), best_cfg=cb, recovered=rec))
T = pd.DataFrame(rows)
T.to_csv(ROOT / "results" / "recovery_table_A.csv", index=False)
if len(T):
    crit = T[(T.n_in_sample >= 50) & (T.K_ref > 0.1)]
    print(f"{len(T)} family x job entries; recovered {T.recovered.mean():.0%}; "
          f"criterion set (n>=50, K_ref>0.1): {crit.recovered.sum()}/{len(crit)} = {crit.recovered.mean():.0%}")
    print(T.groupby("cls").recovered.agg(["sum", "count"]).to_string())
    with pd.option_context("display.width", 220, "display.max_rows", 300):
        print(T.sort_values(["recovered", "n_in_sample"], ascending=[True, False]).head(40).to_string(index=False))
