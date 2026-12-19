"""Idea 3 — V-shape and spin-step searches in the regions outside the main scan (2.15-3.30 au, sin i < 0.40).

PRE-REGISTERED (2026-12-19, before running; numbers fixed from the coverage survey only):
  Samples (proper a, sin i; D <= 50 km; size source; completeness cut):
    HUN_H     Hungaria 1.78-2.06, sin i 0.30-0.60; D from H with pV = 0.40 (region is ~95% bright E/X;
              WISE covers only 475 bodies); H <= 17.5.
    PHO_dark  Phocaea  2.20-2.48, sin i 0.33-0.60; WISE D, pV < 0.12 (not Sd); H <= 15.25.
    PHO_bright                 same, pV >= 0.12.
    CYB_dark  Cybele   3.30-3.70, sin i < 0.30; WISE D, pV < 0.12; H <= 14.5.
    CYB_H                      same region; D from H with pV = 0.06 (95% dark); H <= 16.0.
  Stage A = all bodies; stage B = outside every known-family V envelope (kv_fin == 0).
  V-scan: run_scan.scan_set (4 configs x 3 sides, K grid 0.02-5), C1 thresholds from NN = 100 size
    permutations; detection = criteria.detect (C1 + 90% contrast), unchanged.
  Stage A validation: each census family with n >= 100 whose envelope vertex lies in the sample's a
    range: detected at (a_c, K_env) ?  Shifted control at a_c +- 0.05 au.
  Stage B: candidates = candidates.find(); null count from 20 size-permuted catalogues.
  Sensitivity: 40 injections each of N = 60 and 120 members, age 4 Gyr (K from C = 4e-4 (2.5/a_c)^2),
    a_c uniform in the sample's a range (+-0.03 margin), D from the sample's Dmin to 50 km, alpha 2.5;
    paired excess efficiency = P(det | injected) - P(det | real stage-B map at the same truth).
  Spin step (src/spin_scan.stat_maps; |beta| >= 15; combined spins): dark+bright together per region
    (too few spins to split), stage A and B, 500 sign permutations; peaks p < 0.05 reported and matched
    to census vertices (+-0.03 au).
  A stage-B V candidate counts as a ghost-family claim only if the candidate count exceeds the null
  count (Poisson p < 0.05) AND it is unmatched by a spin-step halo; otherwise "candidates, not discoveries".
Ledger: results/quiet/<job>.json (written last, atomically). Rerun skips finished jobs.
Usage: caffeinate -i .venv/bin/python src/quiet_regions.py --workers 6 ; then --report
"""
import argparse, hashlib, json, os, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs, run_scan as R, criteria as CR, candidates as CA

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "quiet"; OUT.mkdir(parents=True, exist_ok=True)
SAMPLES = {
    "HUN_H":      dict(a=(1.78, 2.06), s=(0.30, 0.60), size="H", pV=0.40, Hlim=17.5),
    "PHO_dark":   dict(a=(2.20, 2.48), s=(0.33, 0.60), size="wise", cls="dark", pV=0.06, Hlim=15.25),
    "PHO_bright": dict(a=(2.20, 2.48), s=(0.33, 0.60), size="wise", cls="bright", pV=0.22, Hlim=15.25),
    "CYB_dark":   dict(a=(3.30, 3.70), s=(0.00, 0.30), size="wise", cls="dark", pV=0.06, Hlim=14.5),
    "CYB_H":      dict(a=(3.30, 3.70), s=(0.00, 0.30), size="H", pV=0.06, Hlim=16.0),
}
NN, NNULL, NINJ = 100, 20, 40
_M = None


def cat():
    global _M
    if _M is None:
        m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "H", "D", "pV", "number", "fin"])
        m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
        m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
        _M = m
    return _M


def sample(name, stage):
    c = SAMPLES[name]; m = cat()
    w = (m.a > c["a"][0]) & (m.a < c["a"][1]) & (m.sini >= c["s"][0]) & (m.sini < c["s"][1]) & (m.H <= c["Hlim"])
    s = m[w].copy()
    if c["size"] == "H":
        s["Dz"] = 1329 / np.sqrt(c["pV"]) * 10 ** (-s.H / 5)
    else:
        s = s[s.D.notna() & s.pV.notna()]
        s = s[(s.pV < R.PV_SPLIT) & (s.cls != "Sd")] if c["cls"] == "dark" else s[s.pV >= R.PV_SPLIT]
        s["Dz"] = s.D
    Dmin = 1329 / np.sqrt(c["pV"]) * 10 ** (-c["Hlim"] / 5)
    s = s[(s.Dz >= Dmin) & (s.Dz <= R.DMAX)]
    if stage == "B":
        s = s[s.kv == 0]
    return s, Dmin


def grid(name):
    a0, a1 = SAMPLES[name]["a"]
    return np.arange(a0 + 0.005, a1 - 0.0049, 0.002)


def maps_of(res):
    return {f"{c}_{sd}": res[c][sd][R.key_of(c)] for c in R.CONFIGS for sd in R.SIDES}


def K_age(ac, pV, gyr=4.0):
    return vs.C_to_K(gyr * 1e-4 * (2.5 / ac) ** 2, pV)


def run(job):
    name, stage = job
    fj = OUT / f"{name}_{stage}.json"
    if fj.exists():
        return name, stage, "skip"
    t0 = time.time(); c = SAMPLES[name]
    s, Dmin = sample(name, stage); ac = grid(name); a, D = s.a.values, s.Dz.values
    rng = np.random.default_rng(int(hashlib.md5(f"{name}{stage}".encode()).hexdigest()[:8], 16))
    info = dict(name=name, stage=stage, N=int(len(s)), Dmin=float(Dmin))
    if len(s) < 60:
        info["status"] = "too_few"; _w(fj, info); return name, stage, "too_few"
    res = R.scan_set(a, D, ac); M = maps_of(res)
    nulls = {cf: [] for cf in R.CONFIGS}
    for _ in range(NN):
        g = R.gmax(R.scan_set(a, rng.permutation(D), ac))
        for cf in R.CONFIGS:
            nulls[cf].append(g[cf])
    thr = {cf: float(np.quantile(nulls[cf], 0.95)) for cf in R.CONFIGS}
    info.update(thr=thr)
    if stage == "A":
        env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv")
        env = env[(env.n >= 100) & (env.ac > ac[0]) & (env.ac < ac[-1])]
        rec = []
        for _, e in env.iterrows():
            K = vs.C_to_K(e.Cenv, c["pV"])
            det = CR.detect(M, ac, R.K_GRID, R.CONFIGS, R.SIDES, thr, e.ac, K)[0]
            sh = [CR.detect(M, ac, R.K_GRID, R.CONFIGS, R.SIDES, thr, e.ac + d, K)[0]
                  for d in (-0.05, 0.05) if ac[0] < e.ac + d < ac[-1]]
            rec.append(dict(fin=int(e.fin), name=e["name"], n=int(e.n), ac=round(float(e.ac), 4), K=round(float(K), 3),
                            detected=bool(det), shifted=[bool(x) for x in sh]))
        info["recovery"] = rec
    else:
        info["candidates"] = CA.find(M, ac, thr)
        for d in info["candidates"]:
            d["age_gyr"] = round(float(vs.age_gyr(d["K"], c["pV"], d["ac"])), 2)
        info["null_counts"] = [len(CA.find(maps_of(R.scan_set(a, rng.permutation(D), ac)), ac, thr)) for _ in range(NNULL)]
        inj = []
        for n in (60, 120):
            for _ in range(NINJ):
                a_c = rng.uniform(ac[0] + 0.03, ac[-1] - 0.03); K = K_age(a_c, c["pV"])
                ai, Di = vs.inject_family(rng, a_c, K, n, Dmin, R.DMAX)
                keep = (ai > ac[0] - 0.005) & (ai < ac[-1] + 0.005)
                Mi = maps_of(R.scan_set(np.r_[a, ai[keep]], np.r_[D, Di[keep]], ac))
                inj.append(dict(n=n, ac=float(a_c), K=float(K),
                                det=bool(CR.detect(Mi, ac, R.K_GRID, R.CONFIGS, R.SIDES, thr, a_c, K)[0]),
                                base=bool(CR.detect(M, ac, R.K_GRID, R.CONFIGS, R.SIDES, thr, a_c, K)[0])))
        info["injections"] = inj
    info.update(status="done", seconds=round(time.time() - t0, 1)); _w(fj, info)
    return name, stage, f"done {info['seconds']}s N={len(s)}"


def _w(f, d):
    tmp = f.with_suffix(".tmp"); tmp.write_text(json.dumps(d, indent=1)); os.replace(tmp, f)


def spin_steps():
    import spin_scan as SS, delbo_spin as DS
    env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv"); env = env[env.n >= 100]
    m = cat().merge(DS.load_spins(), on="number"); m = m[np.abs(m.beta) >= 15]
    rows = []
    regs = {"Hungaria": ((1.78, 2.06), (0.30, 0.60)), "Phocaea": ((2.20, 2.48), (0.33, 0.60)), "Cybele": ((3.30, 3.70), (0.0, 0.30))}
    for rn, ((a0, a1), (s0, s1)) in regs.items():
        for stage in "AB":
            g = m[(m.a > a0) & (m.a < a1) & (m.sini >= s0) & (m.sini < s1)]
            pv = 0.40 if rn == "Hungaria" else np.where(g.pV.notna(), g.pV, 0.06 if rn == "Cybele" else 0.22)
            g = g.assign(Dz=np.where(g.D.notna(), g.D, 1329 / np.sqrt(pv) * 10 ** (-g.H / 5)))
            g = g[g.Dz <= 100]
            if stage == "B":
                g = g[g.kv == 0]
            acg = np.arange(a0 + 0.01, a1 - 0.0099, 0.004); a, D = g.a.values, g.Dz.values
            r = (g.beta.values < 0).astype(float)
            rng = np.random.default_rng(11)
            P = np.column_stack([r] + [rng.permutation(r) for _ in range(500)])
            S = SS.stat_maps(a, D, P, acg); Smax = S.max(1)            # acg x (1+500)
            prof, nullmax = Smax[:, 0], Smax[:, 1:].max(0)
            order = np.argsort(prof)[::-1]; picked = []
            for i in order:
                if not np.isfinite(prof[i]) or prof[i] <= 0 or any(abs(acg[i] - acg[j]) < 0.03 for j in picked):
                    continue
                p = float(np.mean(nullmax >= prof[i]))
                if p >= 0.05:
                    break
                picked.append(i)
                # (fix 2026-12-19, before interpreting: match only families whose sin-i centre lies in the
                #  region's slab; the first run matched low-i inner-belt families to high-i Phocaea steps)
                near = env[(np.abs(env.ac - acg[i]) < 0.03) & (env.s0 >= s0) & (env.s0 < s1)]
                rows.append(dict(region=rn, stage=stage, N=len(g), ac=round(float(acg[i]), 3), S=round(float(prof[i]), 2),
                                 p_global=p, match=";".join(near.name.astype(str)) or "UNMATCHED"))
            if not picked:
                rows.append(dict(region=rn, stage=stage, N=len(g), ac=np.nan, S=np.nan, p_global=np.nan, match="no peak p<0.05"))
    return pd.DataFrame(rows)


def report():
    out = []
    def P(*x):
        s = " ".join(map(str, x)); print(s); out.append(s)
    for name in SAMPLES:
        for stage in "AB":
            f = OUT / f"{name}_{stage}.json"
            if not f.exists():
                P(name, stage, "MISSING"); continue
            d = json.loads(f.read_text())
            if d["status"] != "done":
                P(f"{name} {stage}: N={d['N']} too few"); continue
            if stage == "A":
                for r in d["recovery"]:
                    P(f"{name} A  N={d['N']:5d}  {r['name']:12s} n={r['n']:5d} ac={r['ac']:.3f} K={r['K']:.2f}  detected={r['detected']}  shifted={r['shifted']}")
                if not d["recovery"]:
                    P(f"{name} A  N={d['N']:5d}  (no census family with n>=100 has its vertex here)")
            else:
                nc, nn = len(d["candidates"]), np.mean(d["null_counts"])
                I = pd.DataFrame(d["injections"]); e = I.groupby("n").apply(lambda g: g.det.mean() - g.base.mean())
                P(f"{name} B  N={d['N']:5d}  candidates {nc} vs null {nn:.2f} (Poisson p = {stats.poisson.sf(nc - 1, max(nn, 1e-3)):.3g}); "
                  f"4-Gyr excess efficiency N=60: {e.get(60, np.nan):.2f}, N=120: {e.get(120, np.nan):.2f}")
                for c in d["candidates"]:
                    P(f"      cand ac={c['ac']:.3f} K={c['K']:.2f} z={c['z']:.1f} {c['cfg']}/{c['side']} contrast={c['contrast']:.2f} age={c['age_gyr']} Gyr")
    P("\nSPIN STEPS (combined spins, |beta| >= 15, peaks with global p < 0.05):")
    sp = spin_steps(); P(sp.to_string(index=False)); sp.to_csv(OUT / "spin_steps.csv", index=False)
    (ROOT / "results" / "quiet_regions.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=6); ap.add_argument("--report", action="store_true")
    o = ap.parse_args()
    if o.report:
        report(); sys.exit()
    J = [(n, s) for n in SAMPLES for s in "AB"]
    for n, s in J:
        print(n, s, "N =", len(sample(n, s)[0]), flush=True)
    with Pool(o.workers) as pool:
        for r in pool.imap_unordered(run, J):
            print(time.strftime("%F %T"), *r, flush=True)
    print("ALL DONE", flush=True)
