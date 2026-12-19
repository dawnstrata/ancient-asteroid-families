"""Belt-wide V-shape scan runner (M3 stage A / M4 stage B). Resumable, parallel, safe to kill.

Jobs = stage x class x region x inclination slab.
  stage A : all objects (known-family recovery, validation)
  stage B : objects outside every known-family V envelope (ghost search)
  classes : Tier A (Gaia DR4 spectral): C, D, S, X, V ; Tier B (WISE albedo): dark (excl. 'Sd'), bright
  regions : inner 2.15-2.50 (sin i < 0.30), middle 2.50-2.82, pristine 2.82-2.96, outer 2.96-3.30
            (middle/pristine/outer split into lo sin i < 0.20 and hi 0.20-0.40)
Each job runs 4 filter configs x 3 sides (left/right/both):
  frac  : fractional u-band, w=0.40        (young/compact families)
  aw03  : a_w lobes, 0.030 au              (Bolin/Delbo/Ferrone)
  aw056 : a_w lobes, 0.056 au
  void  : a_w=0.056 interior lobe, Poisson deficit of everything beyond the border (ancient families)
and NN size-permuted catalogues (C1 null; global max per config, look-elsewhere included).
Ledger: results/scan/<stage>/<job>.json is written last (atomically) and marks the job done; the
z-maps go to <job>.npz.  Rerunning skips finished jobs.
Usage: caffeinate -i .venv/bin/python src/run_scan.py --stage A --nn 50 --workers 6 [--only NAME]
"""
import argparse, hashlib, json, os, sys, time, traceback
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs

ROOT = Path(__file__).resolve().parents[1]
PV_SPLIT = 0.12328
CLASS_PV = {"C": 0.06, "D": 0.06, "dark": 0.06, "S": 0.25, "X": 0.20, "V": 0.35, "bright": 0.22}
REGIONS = {"inner": (2.15, 2.50, 15.25), "middle": (2.50, 2.82, 15.0),
           "pristine": (2.82, 2.96, 15.0), "outer": (2.96, 3.30, 15.0)}   # H at 50% WISE completeness
SLABS = {"inner": {"all": (0.0, 0.30)}, "middle": {"lo": (0.0, 0.20), "hi": (0.20, 0.40)},
         "pristine": {"lo": (0.0, 0.20), "hi": (0.20, 0.40)}, "outer": {"lo": (0.0, 0.20), "hi": (0.20, 0.40)}}
CONFIGS = {"frac": dict(mode="frac", w=0.40), "aw03": dict(mode="aw", aw=0.030),
           "aw056": dict(mode="aw", aw=0.056), "void": dict(mode="aw", aw=0.056, void=True)}
SIDES = ("left", "right", "both")
K_GRID = np.logspace(np.log10(0.02), np.log10(5.0), 70)
DMAX = 50.0     # D > 50 km bodies are candidate planetesimals; excluded from family scans
DAMAX = 0.40

_CAT = None


def load_cat():
    global _CAT
    if _CAT is None:
        m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "e", "sini", "H", "D", "pV", "fin", "number"])
        m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
        m["kv_fin"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
        _CAT = m[m.D.notna() & m.pV.notna() & (m.a > 2.1) & (m.a < 3.35)].copy()
    return _CAT


def sample(job):
    m = load_cat()
    a0, a1, Hlim = REGIONS[job["region"]]
    s0, s1 = SLABS[job["region"]][job["slab"]]
    Dmin = 1329 / np.sqrt(CLASS_PV[job["cls"]]) * 10 ** (-Hlim / 5)
    sel = (m.a > a0) & (m.a < a1) & (m.sini >= s0) & (m.sini < s1) & (m.D >= Dmin) & (m.D <= DMAX)
    c = job["cls"]
    if c == "dark":
        sel &= (m.pV < PV_SPLIT) & (m.cls != "Sd")
    elif c == "bright":
        sel &= (m.pV >= PV_SPLIT)
    else:
        sel &= (m.cls == c)
    if job["stage"] == "B":
        sel &= (m.kv_fin == 0)
    return m[sel], Dmin


def jobs(stage):
    out = []
    for cls in ("dark", "bright", "C", "D", "S", "X", "V"):
        for reg, sl in SLABS.items():
            for slab in sl:
                out.append(dict(stage=stage, cls=cls, region=reg, slab=slab, name=f"{stage}_{cls}_{reg}_{slab}"))
    return out


def scan_set(a, D, ac):
    return {cfg: {sd: vs.scan(a, D, ac, K_GRID, side=sd, da_max=DAMAX, nmin=15 if cfg != "void" else 5, **kw)
                  for sd in SIDES} for cfg, kw in CONFIGS.items()}


def key_of(cfg):
    return "z_void" if cfg == "void" else "z"


def gmax(res):
    return {cfg: float(max(np.nanmax(r[sd][key_of(cfg)]) if np.isfinite(r[sd][key_of(cfg)]).any() else -np.inf
                           for sd in SIDES)) for cfg, r in res.items()}


def run_job(args):
    job, nn = args
    outdir = ROOT / "results" / "scan" / job["stage"]
    fj = outdir / f"{job['name']}.json"
    if fj.exists():
        return job["name"], "skip", 0.0
    t0 = time.time()
    try:
        s, Dmin = sample(job)
        info = dict(job=job, N=int(len(s)), Dmin=float(Dmin), nn=nn, K_grid=K_GRID.tolist(), configs=list(CONFIGS))
        if len(s) < 60:
            info.update(status="too_few")
            _write_json(fj, info)
            return job["name"], "too_few", time.time() - t0
        a0, a1, _ = REGIONS[job["region"]]
        ac = np.arange(a0 + 0.005, a1 - 0.0049, 0.002)
        a, D = s.a.values, s.D.values
        res = scan_set(a, D, ac)
        seed = int(hashlib.md5(job["name"].encode()).hexdigest()[:8], 16)
        rng = np.random.default_rng(seed)
        nulls = {cfg: [] for cfg in CONFIGS}
        for _ in range(nn):
            g = gmax(scan_set(a, rng.permutation(D), ac))
            for cfg in CONFIGS:
                nulls[cfg].append(g[cfg])
        peaks = {}
        for cfg in CONFIGS:
            thr = float(np.quantile(nulls[cfg], 0.95)) if nn else 3.0
            lst = []
            for sd in SIDES:
                for p in vs.peaks(res[cfg][sd], zmin=min(thr, 3.0), top=15, key=key_of(cfg), min_sep_logK=0.12):
                    i = int(np.argmin(np.abs(ac - p[0]))); k = int(np.argmin(np.abs(K_GRID - p[1])))
                    lst.append(dict(side=sd, ac=round(float(p[0]), 4), K=round(float(p[1]), 4), z=round(float(p[2]), 3),
                                    Nin=int(p[3]), Nout=int(p[4]),
                                    prom=round(vs.prominence(res[cfg][sd], i, k, key=key_of(cfg)), 2),
                                    p_global=float(np.mean(np.array(nulls[cfg]) >= p[2])) if nn else None,
                                    age_gyr=round(float(vs.age_gyr(p[1], CLASS_PV[job["cls"]], p[0])), 2)))
            peaks[cfg] = dict(thr95=thr, null_max=nulls[cfg], peaks=sorted(lst, key=lambda d: -d["z"]))
        maps = {f"{cfg}_{sd}": res[cfg][sd][key_of(cfg)].astype(np.float32) for cfg in CONFIGS for sd in SIDES}
        maps.update({f"{cfg}_{sd}_Nin": res[cfg][sd]["Nin"].astype(np.int32) for cfg in CONFIGS for sd in SIDES})
        tmp = outdir / f".{job['name']}.tmp.npz"
        np.savez_compressed(tmp, ac=ac, K=K_GRID, **maps)
        os.replace(tmp, outdir / f"{job['name']}.npz")
        info.update(status="done", ac_range=[float(ac[0]), float(ac[-1])], gmax_real=gmax(res), results=peaks,
                    seconds=round(time.time() - t0, 1))
        _write_json(fj, info)
        return job["name"], "done", time.time() - t0
    except Exception:
        (outdir / f"{job['name']}.err").write_text(traceback.format_exc())
        return job["name"], "error", time.time() - t0


def _write_json(f, d):
    f.parent.mkdir(parents=True, exist_ok=True)
    tmp = f.with_name("." + f.name + ".tmp")
    tmp.write_text(json.dumps(d, indent=1, default=float))
    os.replace(tmp, f)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="A"); ap.add_argument("--nn", type=int, default=50)
    ap.add_argument("--workers", type=int, default=6); ap.add_argument("--only", default=None)
    o = ap.parse_args()
    (ROOT / "results" / "scan" / o.stage).mkdir(parents=True, exist_ok=True)
    J = [j for j in jobs(o.stage) if (o.only is None or o.only in j["name"])]
    # biggest samples first so the tail of the run is short jobs
    load_cat()
    J.sort(key=lambda j: -len(sample(j)[0]))
    print(time.strftime("%F %T"), f"stage {o.stage}: {len(J)} jobs, nn={o.nn}, workers={o.workers}", flush=True)
    with Pool(o.workers) as pool:
        for name, st, dt in pool.imap_unordered(run_job, [(j, o.nn) for j in J]):
            print(time.strftime("%F %T"), f"{st:8s} {name} ({dt/60:.1f} min)", flush=True)
    print(time.strftime("%F %T"), "all done", flush=True)
