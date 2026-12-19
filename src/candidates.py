"""Stage-B ghost-family candidates with the pre-registered criteria (src/criteria.py).

For each finished stage-B job:
  * candidate seeds = NMS peaks (any config x side) with z >= that config's C1 95% threshold
  * a seed is a CANDIDATE if criteria.detect() passes at its own (a_c, K)
  * the same procedure on NNULL fresh size-permuted catalogues gives the null candidate count
Extra vetting columns (not used for selection): prominence, number of configs that pass on their own,
age from the Ferrone/Nesvorny law, and the Gaia DR4 class mix of bodies in the interior a_w lobe.
Output: results/candidates_B.csv, results/candidates_B_nulls.csv
Usage: caffeinate -i .venv/bin/python src/candidates.py [--nnull 20] [--workers 6]
"""
import argparse, hashlib, json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs, run_scan as R, criteria as CR

ROOT = Path(__file__).resolve().parents[1]


def find(maps, ac, thr):
    seeds = []
    for c in R.CONFIGS:
        for sd in R.SIDES:
            Z = np.nan_to_num(maps[f"{c}_{sd}"], nan=-np.inf)
            for flat in np.argsort(Z, axis=None)[::-1][:400]:
                i, k = np.unravel_index(flat, Z.shape)
                if Z[i, k] < thr[c]:
                    break
                if any(abs(ac[i] - p[0]) < 0.02 and abs(np.log10(R.K_GRID[k] / p[1])) < 0.15 for p in seeds):
                    continue
                seeds.append((ac[i], R.K_GRID[k], Z[i, k], c, sd))
    out = []
    for (a0, K0, z0, c, sd) in sorted(seeds, key=lambda t: -t[2]):
        if any(abs(a0 - o["ac"]) < CR.MIN_SEP and abs(np.log10(K0 / o["K"])) < CR.BOX_DLOGK for o in out):
            continue
        ok, zb, frac = CR.detect(maps, ac, R.K_GRID, R.CONFIGS, R.SIDES, thr, a0, K0)
        if ok:
            nconf = sum(CR.detect(maps, ac, R.K_GRID, [cc], R.SIDES, thr, a0, K0)[0] for cc in R.CONFIGS)
            out.append(dict(ac=round(float(a0), 4), K=round(float(K0), 4), z=round(float(z0), 2), cfg=c, side=sd,
                            contrast=round(frac, 3), n_configs_pass=int(nconf)))
    return out


def run(args):
    job, nnull = args
    fj = ROOT / "results" / "scan" / "B" / f"{job['name']}.json"
    if not fj.exists():
        return job["name"], [], []
    info = json.loads(fj.read_text())
    if info.get("status") != "done":
        return job["name"], [], []
    thr = {c: info["results"][c]["thr95"] for c in R.CONFIGS}
    Z = np.load(fj.with_suffix(".npz")); ac = Z["ac"]
    maps = {f"{c}_{sd}": Z[f"{c}_{sd}"] for c in R.CONFIGS for sd in R.SIDES}
    cands = find(maps, ac, thr)
    s, _ = R.sample(job); pV = R.CLASS_PV[job["cls"]]
    full = R.load_cat()
    for d in cands:
        d.update(job=job["name"], cls=job["cls"], region=job["region"], slab=job["slab"], N=len(s),
                 age_gyr=round(float(vs.age_gyr(d["K"], pV, d["ac"])), 2))
        # interior-lobe members (a_w = 0.056) on the detected side(s), and their Gaia class mix
        da = s.a.values - d["ac"]; ad = np.abs(da)
        lo, mid, _ = vs._bounds(ad, d["K"], "aw", 0.4, 0.056)
        side_ok = (da < 0) if d["side"] == "left" else (da > 0) if d["side"] == "right" else np.ones(len(s), bool)
        inl = side_ok & (s.D.values > lo) & (s.D.values <= mid)
        mix = s.cls[inl].value_counts(normalize=True).round(2).to_dict()
        d.update(n_lobe=int(inl.sum()), lobe_cls_mix=json.dumps(mix))
    nulls = []
    rng = np.random.default_rng(int(hashlib.md5((job["name"] + "cand").encode()).hexdigest()[:8], 16))
    for r in range(nnull):
        res = R.scan_set(s.a.values, rng.permutation(s.D.values), ac)
        nm = {f"{c}_{sd}": res[c][sd][R.key_of(c)] for c in R.CONFIGS for sd in R.SIDES}
        nulls.append(dict(job=job["name"], rep=r, n_cand=len(find(nm, ac, thr))))
    return job["name"], cands, nulls


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--nnull", type=int, default=20)
    ap.add_argument("--workers", type=int, default=6); o = ap.parse_args()
    J = R.jobs("B"); C, N = [], []
    with Pool(o.workers) as pool:
        for name, c, n in pool.imap_unordered(run, [(j, o.nnull) for j in J]):
            C += c; N += n
            print(time.strftime("%F %T"), name, f"{len(c)} candidates; null mean {np.mean([x['n_cand'] for x in n]) if n else float('nan'):.2f}", flush=True)
    pd.DataFrame(C).to_csv(ROOT / "results" / "candidates_B.csv", index=False)
    pd.DataFrame(N).to_csv(ROOT / "results" / "candidates_B_nulls.csv", index=False)
    print("done", len(C), "candidates")
