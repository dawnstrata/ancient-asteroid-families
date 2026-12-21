"""Idea 6 — map-level forward model: how many ancient (2.5-4.5 Gyr) ghost families can each sample hide?

Instead of detecting individual families (which saturates on real data: idea 5), compare a whole-map
statistic of the real stage-B sample with simulated belts that contain k planted ghost families.

PRE-REGISTERED (2026-12-21, before running):
  Samples: the 14 run_scan stage-B samples (non-family, WISE D <= 50 km), dark/bright x region x slab.
  Ghost-free background: real a values with sizes permuted within the sample (erases V-shapes, keeps
    the a-distribution and SFD); spins of the real spin bodies redrawn from the best free edge-sorting
    model (src/edge_sorting.py, zone = the run_scan region widened to the bounding major resonances
    nu6 2.10 | 3:1 2.502 | 5:2 2.824 | 7:3 2.957 | 2:1 3.278).
  Ghosts: k in {0, 1, 2, 3, 5, 8} families, each with n members (n = 60 or 120 runs), age uniform
    2.5-4.5 Gyr, a_c uniform in the region (+-0.03), K from the age law with the class pV, sizes from
    vshape.inject_family (sample Dmin to 50 km), spins for the sample's spin fraction, retrograde with
    probability 0.66 inward / 0.34 outward.
  Statistic T = T_V + T_S, each standardised by the k = 0 simulations (mean, sd):
    T_V = mean over a_c of max over K of z_V (max of the aw056/both z and void z), K = spin_scan.KG;
    T_S = mean over a_c of max(0, max over K of the spin-step dlnL).
  40 simulations per (k, n).  Upper limit: the smallest k with P(T_sim(k) <= T_real) <= 0.10 ->
    "fewer than k ghost families of n members (90%)".  If even k = 8 is allowed -> unconstrained (> 8).
  Real excess: P(T_sim(0) >= T_real) reported; a small value means structure the ghost-free model lacks
    (halos, unmodelled dynamics, or ghosts) -- not a detection.
  Validation (before trusting the limits): in each sample, a mock "real" made of the k = 0 background
    plus 3 ghosts of n = 120; the method should give an UL >= 3 in >= 80% of 10 mocks, and the k = 0
    mock an UL <= 2 in >= 50% (sensitivity).
Output: results/forward_ghosts.csv, results/forward_ghosts.txt
"""
import hashlib, json, os, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs, run_scan as R, spin_scan as SS, delbo_spin as DS, edge_sorting as ES

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "forward"; OUT.mkdir(parents=True, exist_ok=True)
KG = SS.KG; KS_GRID = [0, 1, 2, 3, 5, 8]; NSIM = 40; NMOCK = 10
ZONE = {"inner": (2.10, 2.502), "middle": (2.502, 2.824), "pristine": (2.824, 2.957), "outer": (2.957, 3.278)}
ES.KS = np.logspace(np.log10(0.15), np.log10(8.0), 16)


def vmap(a, D, ac):
    r1 = vs.scan(a, D, ac, KG, side="both", da_max=R.DAMAX, nmin=15, mode="aw", aw=0.056)["z"]
    r2 = vs.scan(a, D, ac, KG, side="both", da_max=R.DAMAX, nmin=5, mode="aw", aw=0.056, void=True)["z_void"]
    return np.nan_to_num(np.fmax(r1, r2), nan=-np.inf)


def raw_T(a, D, aS, DS_, rS, ac):
    V = vmap(a, D, ac).max(1); V = np.where(np.isfinite(V), V, np.nan)
    S = SS.stat_maps(aS, DS_, rS[:, None], ac)[:, :, 0].max(1); S = np.where(np.isfinite(S), np.maximum(S, 0), 0)
    return float(np.nanmean(V)), float(np.mean(S))


def run(job):
    cls, reg, slab = job; name = f"{cls}_{reg}_{slab}"; fj = OUT / f"{name}.json"
    if fj.exists():
        return name, "skip"
    t0 = time.time()
    s, Dmin = R.sample(dict(stage="B", cls=cls, region=reg, slab=slab))
    sp = DS.load_spins(); sp = sp[np.abs(sp.beta) >= 15].set_index("number").beta
    hs = s.number.isin(sp.index).values
    if len(s) < 60 or hs.sum() < 30:
        fj.write_text(json.dumps(dict(name=name, status="too_few"))); return name, "too_few"
    a, D = s.a.values, s.D.values; aS, DS_ = a[hs], D[hs]; rS = (sp.loc[s.number.values[hs]].values < 0).astype(float)
    a0, a1, _ = R.REGIONS[reg]; ac = np.arange(a0 + 0.005, a1 - 0.0049, 0.004); pV = R.CLASS_PV[cls]; f_spin = hs.mean()
    rng = np.random.default_rng(int(hashlib.md5(name.encode()).hexdigest()[:8], 16))
    zlo, zhi = ZONE[reg]; EZ = ES.edge_zones(aS, DS_, zlo, zhi)
    best = max(range(len(EZ)), key=lambda c: sum(ES.ll(rS[EZ[c] == j].sum(), (EZ[c] == j).sum()) for j in range(3)))
    pz = np.array([rS[EZ[best] == j].mean() if (EZ[best] == j).any() else 0.5 for j in range(3)]); pr = pz[EZ[best]]

    def simulate(k, n):
        D_bg = rng.permutation(D); r_bg = (rng.random(len(aS)) < pr).astype(float)
        DbgS = D_bg[hs]                      # spin bodies keep their (permuted) sizes
        A, Dd, AS, DdS, RS = [a], [D_bg], [aS], [DbgS], [r_bg]
        for _ in range(k):
            acT = rng.uniform(ac[0] + 0.03, ac[-1] - 0.03); gyr = rng.uniform(2.5, 4.5)
            K = float(vs.C_to_K(gyr * 1e-4 * (2.5 / acT) ** 2, pV))
            ai, Di = vs.inject_family(rng, acT, K, n, Dmin, R.DMAX)
            keep = (ai > a0 - 0.05) & (ai < a1 + 0.05); ai, Di = ai[keep], Di[keep]
            h = rng.random(len(ai)) < f_spin
            A.append(ai); Dd.append(Di); AS.append(ai[h]); DdS.append(Di[h])
            RS.append((rng.random(h.sum()) < np.where(ai[h] < acT, 0.66, 0.34)).astype(float))
        return raw_T(np.concatenate(A), np.concatenate(Dd), np.concatenate(AS), np.concatenate(DdS), np.concatenate(RS), ac)

    res = dict(name=name, status="done", N=int(len(s)), N_spin=int(hs.sum()), real=raw_T(a, D, aS, DS_, rS, ac), sims={})
    for n in (60, 120):
        for k in KS_GRID:
            res["sims"][f"{n}_{k}"] = [simulate(k, n) for _ in range(NSIM)]
    # validation mocks (n = 120): k = 0 and k = 3 "real" catalogues
    res["mock0"] = [simulate(0, 120) for _ in range(NMOCK)]
    res["mock3"] = [simulate(3, 120) for _ in range(NMOCK)]
    res["seconds"] = round(time.time() - t0, 1)
    tmp = fj.with_suffix(".tmp"); tmp.write_text(json.dumps(res)); os.replace(tmp, fj)
    return name, f"done {res['seconds']}s"


def ul(Treal, sims, n, norm):
    for k in KS_GRID:
        T = norm(np.array(sims[f"{n}_{k}"]))
        if np.mean(T <= Treal) <= 0.10:
            return k
    return np.inf


def report():
    from scipy import stats
    out = []; rows = []
    def P(*x):
        s = " ".join(map(str, x)); print(s); out.append(s)
    val = {"ok3": [], "ok0": []}
    for f in sorted(OUT.glob("*.json")):
        d = json.loads(f.read_text())
        if d.get("status") != "done":
            P(f"{d['name']:20s} too few"); continue
        S0 = np.array(d["sims"]["120_0"] + d["sims"]["60_0"]); mu, sd = S0.mean(0), S0.std(0) + 1e-9
        norm = lambda X: ((np.atleast_2d(X) - mu) / sd).sum(1)
        Tr = float(norm(np.array(d["real"]))[0])
        u60, u120 = ul(Tr, d["sims"], 60, norm), ul(Tr, d["sims"], 120, norm)
        p_ex = float(np.mean(norm(np.array(d["sims"]["120_0"])) >= Tr))
        v3 = [ul(float(norm(np.array(m))[0]), d["sims"], 120, norm) >= 3 for m in d["mock3"]]
        v0 = [ul(float(norm(np.array(m))[0]), d["sims"], 120, norm) <= 2 for m in d["mock0"]]
        val["ok3"] += v3; val["ok0"] += v0
        # sensitivity: mean T shift per ghost (n = 120) in units of the k = 0 spread
        sens = float(np.mean(norm(np.array(d["sims"]["120_1"]))) - np.mean(norm(np.array(d["sims"]["120_0"]))))
        rows.append(dict(sample=d["name"], N=d["N"], N_spin=d["N_spin"], T_real=round(Tr, 2), p_excess=p_ex,
                         UL_n60=u60, UL_n120=u120, dT_per_ghost120=round(sens, 2),
                         mock3_UL_ge3=np.mean(v3), mock0_UL_le2=np.mean(v0)))
    T = pd.DataFrame(rows); T.to_csv(ROOT / "results" / "forward_ghosts.csv", index=False)
    P(T.to_string(index=False))
    P(f"\nVALIDATION: mock with 3 ghosts gives UL >= 3 in {np.mean(val['ok3']):.0%} (need >= 80%); "
      f"ghost-free mock gives UL <= 2 in {np.mean(val['ok0']):.0%} (need >= 50% for useful sensitivity)")
    con = T[np.isfinite(T.UL_n120)]
    P(f"constrained samples (n = 120): {len(con)} of {len(T)}; sum of ULs over constrained samples: "
      f"n = 120: {con.UL_n120.sum():.0f}; n = 60: {T.UL_n60[np.isfinite(T.UL_n60)].sum():.0f} over {np.isfinite(T.UL_n60).sum()} samples")
    P(f"samples with real excess structure (p_excess < 0.05): {int((T.p_excess < 0.05).sum())} of {len(T)}")
    (ROOT / "results" / "forward_ghosts.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if "--report" in sys.argv:
        report(); sys.exit()
    jobs = [(c, r, s) for c in ("dark", "bright") for r in R.SLABS for s in R.SLABS[r]]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as pool:
        for r in pool.imap_unordered(run, jobs):
            print(time.strftime("%F %T"), *r, flush=True)
    print("ALL DONE", flush=True)
