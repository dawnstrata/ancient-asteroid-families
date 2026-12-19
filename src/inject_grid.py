"""M5: injection-recovery grid on the stage-B (known families removed) catalogues.

For each stage-B job (class x region x slab), synthetic families are planted into the real catalogue:
  age   in {1, 2, 3, 4} Gyr   -> K from the Ferrone/Nesvorny age law at the vertex: vs.age_gyr inverted
  N     in {15, 30, 60, 120}  members with Dmin <= D <= 30 km *after* the selection function
  alpha in {2.0, 3.0}         cumulative SFD slope
  legs  both (one-sided families are a sub-case for 50% of draws: 'left' or 'right' leg only)
  vertex uniform inside the region (0.03 au from the edges); members outside the region are dropped
Selection: each synthetic member is kept with probability S(H, region) (WISE completeness in H from
results/selection.csv, H from D and the class albedo), i.e. the injected family suffers the same
incompleteness as real asteroids.
Detection: the pre-registered criteria in src/criteria.py (threshold AND contrast against same-K boxes
elsewhere in the region), evaluated at the truth on the full region a_c grid; identical to the rule used
for real stage-B candidates.
Ledger: results/inject/<job>.csv, one row per injection, appended in blocks; resumable.
Usage: caffeinate -i .venv/bin/python src/inject_grid.py --reps 20 --workers 6
"""
import argparse, hashlib, json, os, sys, time, traceback
from itertools import product
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs, run_scan as R, criteria as CR

ROOT = Path(__file__).resolve().parents[1]
AGES = (1.0, 2.0, 3.0, 4.0); NS = (15, 30, 60, 120); ALPHAS = (2.0, 3.0)
SEL = pd.read_csv(ROOT / "results" / "selection.csv")


def K_from_age(age, pV, ac, rho=2.5):
    return age / vs.age_gyr(1.0, pV, ac, rho)


def sel_prob(H, region):
    t = SEL[SEL.region == region].sort_values("H")
    return np.interp(H, t.H.values, t.wise.values, left=1.0, right=0.0)


def make_family(rng, ac, K, n, Dmin, alpha, pV, region, legs):
    """Draw members until n survive the selection function (cap 50x)."""
    a_out, D_out, tries = [], [], 0
    while len(D_out) < n and tries < 50:
        tries += 1
        a, D = vs.inject_family(rng, ac, K, 4 * n, Dmin, 30.0, alpha=alpha, side=legs)
        H = 5 * np.log10(1329 / (np.sqrt(pV) * D))
        keep = rng.random(len(D)) < sel_prob(H, region)
        a_out += list(a[keep]); D_out += list(D[keep])
    return np.array(a_out[:n]), np.array(D_out[:n])


def run(args):
    job, reps = args
    out = ROOT / "results" / "inject" / f"{job['name']}.csv"
    infoB = ROOT / "results" / "scan" / "B" / f"{job['name']}.json"
    if not infoB.exists():
        return job["name"], "no_stageB", 0
    info = json.loads(infoB.read_text())
    if info.get("status") != "done":
        return job["name"], info.get("status"), 0
    thr = {cfg: info["results"][cfg]["thr95"] for cfg in R.CONFIGS}
    done = pd.read_csv(out) if out.exists() else pd.DataFrame()
    grid = [(age, n, al, r) for age, n, al, r in product(AGES, NS, ALPHAS, range(reps))]
    todo = grid[len(done):]
    if not todo:
        return job["name"], "skip", 0
    s, Dmin = R.sample(job)
    a0, a1, _ = R.REGIONS[job["region"]]; pV = R.CLASS_PV[job["cls"]]
    rng = np.random.default_rng(int(hashlib.md5(job["name"].encode()).hexdigest()[:8], 16) + len(done))
    t0 = time.time(); block = []
    for (age, n, al, rep) in todo:
        acv = rng.uniform(a0 + 0.03, a1 - 0.03)
        legs = rng.choice(["both", "both", "left", "right"])
        K = K_from_age(age, pV, acv)
        ai, Di = make_family(rng, acv, K, n, Dmin, al, pV, job["region"], legs)
        inreg = (ai > a0) & (ai < a1)
        ai, Di = ai[inreg], Di[inreg]
        ac = np.arange(a0 + 0.005, a1 - 0.0049, 0.002)   # full region grid (needed for the contrast test)
        res = R.scan_set(np.r_[s.a.values, ai], np.r_[s.D.values, Di], ac)
        maps = {f"{c}_{sd}": res[c][sd][R.key_of(c)] for c in R.CONFIGS for sd in R.SIDES}
        det_all, zb, frac = CR.detect(maps, ac, R.K_GRID, R.CONFIGS, R.SIDES, thr, acv, K)
        det, zbest = {}, {}
        for c in R.CONFIGS:   # per-config diagnostics (same rule restricted to one config)
            d1, z1, _ = CR.detect(maps, ac, R.K_GRID, [c], R.SIDES, thr, acv, K)
            det[c], zbest[c] = d1, z1
        block.append(dict(age=age, n_target=n, alpha=al, rep=rep, ac=round(acv, 4), K=round(K, 4), legs=legs,
                          n_in_region=int(inreg.sum()), **{f"z_{c}": round(float(zbest[c]), 3) for c in R.CONFIGS},
                          **{f"det_{c}": det[c] for c in R.CONFIGS}, contrast=round(frac, 3), detected=det_all))
        if len(block) >= 16:
            _append(out, block); block = []
    if block:
        _append(out, block)
    return job["name"], "done", time.time() - t0


def _append(out, block):
    out.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(block)
    old = pd.read_csv(out) if out.exists() else None
    new = pd.concat([old, df]) if old is not None else df
    tmp = out.with_name("." + out.name + ".tmp"); new.to_csv(tmp, index=False); os.replace(tmp, out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--workers", type=int, default=6); ap.add_argument("--only", default=None)
    o = ap.parse_args()
    J = [j for j in R.jobs("B") if o.only is None or o.only in j["name"]]
    print(time.strftime("%F %T"), f"injection grid: {len(J)} jobs x {len(AGES)*len(NS)*len(ALPHAS)*o.reps} injections", flush=True)
    with Pool(o.workers) as pool:
        for name, st, dt in pool.imap_unordered(run, [(j, o.reps) for j in J]):
            print(time.strftime("%F %T"), f"{st:10s} {name} ({dt/60:.1f} min)", flush=True)
    print(time.strftime("%F %T"), "all done", flush=True)
