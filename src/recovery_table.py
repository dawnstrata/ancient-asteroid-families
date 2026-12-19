"""M3 validation: known-family recovery in the stage-A blind scans.

For every finished stage-A job and every census family with >= NMIN members in that job's sample:
  reference V = vertex from the H-based envelope fit to the family's FULL membership
                (results/known_family_envelopes.csv) and K_ref = C * 1329 / sqrt(pV_family), C = census C0
                (or the members' 95% envelope when C0 is missing). Member-only V fits proved unreliable
                (e.g. Massalia's fell at 2.20 au onto Flora's V) and are kept only as a diagnostic.
  blind z     = max over configs/sides of the stage-A map within |da_c| < 0.02 au, |log K/K_ref| < 0.3
                (x2: our K runs 1.3-2.4x the C0-derived value, see LOG)
  recovered   = a blind NMS PEAK (top 25 per config x side, z >= that config's 95% global-max threshold from
                size-permuted catalogues) lies within the box. Cell exceedance proved meaningless: shifted boxes
                (+-0.06 au) 'recovered' 43-59% (real maps are above the shuffle threshold almost everywhere).
  CONTRAST version (current): recovered = box max-z >= shuffle threshold AND above the 90th percentile of the
                same-K box max-z at all other vertices >= 0.04 au away (chance rate 10% by construction).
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
env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv").set_index("fin")
rows = []


def nms_peaks(Zm, ac, K, zmin, top=25, sep_a=0.02, sep_logK=0.15):
    Z = np.nan_to_num(Zm, nan=-np.inf); out = []
    for flat in np.argsort(Z, axis=None)[::-1]:
        i, k = np.unravel_index(flat, Z.shape)
        if Z[i, k] < zmin or len(out) >= top:
            break
        if any(abs(ac[i] - p[0]) < sep_a and abs(np.log10(K[k] / p[1])) < sep_logK for p in out):
            continue
        out.append((ac[i], K[k], Z[i, k]))
    return out
for fj in sorted((ROOT / "results" / "scan" / "A").glob("A_*.json")):
    info = json.loads(fj.read_text())
    if info.get("status") != "done":
        continue
    job = info["job"]; s, _ = R.sample(job)
    Z = np.load(fj.with_suffix(".npz")); ac, K = Z["ac"], Z["K"]
    for fin, n in s.fin.dropna().astype(int).value_counts().items():
        if n < NMIN:
            continue
        if fin not in env.index:
            continue
        e = env.loc[fin]; row = ft.loc[fin] if fin in ft.index else None
        Cref = e.C0 if np.isfinite(e.C0) else e.C95
        pvf = row["pV"] if (row is not None and row["pV"] > 0) else R.CLASS_PV[job["cls"]]
        acr, Kr = float(e.ac), float(vs.C_to_K(Cref, pvf))
        if not (ac[0] - 0.02 <= acr <= ac[-1] + 0.02):
            continue
        mem = s[s.fin == fin]
        rm = vs.scan(mem.a.values, mem.D.values, ac, K, side="both", da_max=R.DAMAX, nmin=10, **R.CONFIGS["aw03"])
        zref = float(np.nanmax(rm["z"])) if np.isfinite(rm["z"]).any() else np.nan
        best_ref = (acr, Kr, zref)
        # contrast criterion: box max-z at the family vs the same-K box at every other vertex >= 0.04 au away
        Kbox = np.abs(np.log10(K / Kr)) < 0.3
        allmax = np.full(len(ac), -np.inf); bestcfg = [None] * len(ac)
        thr_ok = np.zeros(len(ac), bool)
        for c in R.CONFIGS:
            thr = info["results"][c]["thr95"]
            for sd in R.SIDES:
                zk = np.nanmax(np.where(Kbox[None, :], np.nan_to_num(Z[f"{c}_{sd}"], nan=-np.inf), -np.inf), 1)
                upd = zk > allmax
                allmax = np.where(upd, zk, allmax)
                for ii in np.flatnonzero(upd):
                    bestcfg[ii] = f"{c}_{sd}"
                thr_ok |= zk >= thr
        # box at a_c: max over |a - a_c| < 0.02
        def boxmax(a_c):
            w = np.abs(ac - a_c) < 0.02
            return (np.max(allmax[w]) if w.any() else -np.inf), (bool(thr_ok[w].any()) if w.any() else False)
        zb, okthr = boxmax(acr)
        cb = bestcfg[int(np.argmin(np.abs(ac - acr)))]
        others = [boxmax(x)[0] for x in np.arange(ac[0], ac[-1] + 1e-9, 0.01) if abs(x - acr) >= 0.04]
        q90 = np.quantile(others, 0.9) if len(others) >= 5 else np.inf
        contrast = float(np.mean(np.array(others) < zb)) if others else np.nan
        rec = bool(okthr and zb > q90)
        rec_shift = [np.nan]
        rows.append(dict(contrast_pct=round(contrast, 3), n_other_boxes=len(others), job=job["name"], cls=job["cls"], region=job["region"], slab=job["slab"], fin=fin,
                         name=row["name"] if row is not None else "?", tax_cat=row["tax"] if row is not None else "?",
                         age_cat=row["age"] if row is not None else np.nan, n_in_sample=int(n), frac_of_sample=round(n / len(s), 3),
                         ac_ref=round(float(acr), 3), K_ref=round(float(Kr), 3), z_members_only=round(float(best_ref[2]), 2),
                         z_blind=round(float(zb), 2), best_cfg=cb, recovered=rec))
T = pd.DataFrame(rows)
T.to_csv(ROOT / "results" / "recovery_table_A.csv", index=False)
if len(T):
    crit = T[(T.n_in_sample >= 50) & (T.K_ref > 0.1)]
    print(f"{len(T)} family x job entries; recovered {T.recovered.mean():.0%}; "
          f"criterion set (n>=50, K_ref>0.1): {crit.recovered.sum()}/{len(crit)} = {crit.recovered.mean():.0%}")
    print("chance rate of the contrast criterion: 10% by construction (box must beat 90% of same-K boxes elsewhere)")
    print(T.groupby("cls")[["recovered", "contrast_pct"]].agg(["mean", "count"]).round(2).to_string())
    with pd.option_context("display.width", 220, "display.max_rows", 300):
        print(T.sort_values(["recovered", "n_in_sample"], ascending=[True, False]).head(40).to_string(index=False))
