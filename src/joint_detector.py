"""Idea 5 — joint family detector: Yarkovsky V-shape (sizes) + spin-sense step (spins), combined.

PRE-REGISTERED (2026-12-21, before running):
  Samples: run_scan regions x slabs x {dark, bright} (14), stage A (all bodies) and B (kv == 0), sizes
    = WISE D within the run_scan completeness cut (run_scan.sample), D <= 50 km.  Spin subset: those
    with combined spins and |beta| >= 15.
  Grid: a_c every 0.004 au across the region; K = spin_scan.KG (12 log steps 0.15-3 au km).
  Terms at each cell (a_c, K):
    V = max(z of config aw056/both, z_void of config void/both)   (vshape.scan; ancient-family configs)
    S = signed spin-step dlnL in the same V (spin_scan.stat_maps; positive = Yarkovsky sense)
  Local p-values from 100 permutations each (sizes permuted for V; spin signs permuted for S):
    p = (1 + #null >= obs) / 101 at that cell.  Joint X = -2 ln p_V - 2 ln p_S (Fisher).
    Single-term detectors in the same framework: XV = -2 ln p_V, XS = -2 ln p_S.
  Global thresholds: the 95% quantile of the map maximum over the 100 paired permutation replicas,
    for each of X, XV, XS.
  Detection at a truth (a_c, K): max statistic in the box |da| < 0.02, |log10 K'/K| < 0.3 exceeds
    the global threshold.
  Injections (stage B samples): 15 each of N = 60, 120 members x age 2, 4 Gyr; a_c uniform in the
    region (+-0.03 margin); K from the age law (vshape.C_to_K, class pV); sizes vshape.inject_family;
    a member gets a spin with the sample's spin fraction, retrograde with probability 0.66 if a < a_c and
    0.34 if a > a_c (the known-family inward/outward rates).  Excess efficiency = P(det | injected) -
    P(det | real map at the same truth), per statistic.
  Stage A validation: census families (n >= 100, sin i centre in the slab) at their envelope (a_c, K)
    against shifted controls (+-0.05 au), per statistic.
  Stage B: joint peaks (>= 0.03 au apart) with global p < 0.05, labelled by spin_attrib.label.  A
    candidate must also have an edge-null spin step (results/spin_scan_edge/ALL.csv, same class,
    +-0.02 au) to count as surviving edge sorting.
  Usefulness rule: the joint detector is "useful" if its belt-average excess efficiency at 4 Gyr,
    N = 60 beats the better single term by >= 0.05.
  Gaia-spectrum term dropped: shown uninformative for family coherence in the Delbo test.
Ledger: results/joint/<stage>_<sample>.json.  Usage: caffeinate -i .venv/bin/python src/joint_detector.py [workers]; --report
"""
import hashlib, json, os, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs, run_scan as R, spin_scan as SS, delbo_spin as DS

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "joint"; OUT.mkdir(parents=True, exist_ok=True)
NP, NI = 100, 15
KG = SS.KG
_SP = None


def spins():
    global _SP
    if _SP is None:
        s = DS.load_spins(); _SP = s[np.abs(s.beta) >= 15].set_index("number").beta
    return _SP


def vmap(a, D, ac):
    r1 = vs.scan(a, D, ac, KG, side="both", da_max=R.DAMAX, nmin=15, mode="aw", aw=0.056)["z"]
    r2 = vs.scan(a, D, ac, KG, side="both", da_max=R.DAMAX, nmin=5, mode="aw", aw=0.056, void=True)["z_void"]
    return np.nan_to_num(np.fmax(r1, r2), nan=-np.inf)


def smap(a, D, Rm, ac):
    return SS.stat_maps(a, D, Rm, ac)          # (G, K, P)


def pvals(obs, null):
    """obs (G,K) or (G,K,M); null (G,K,P) -> p with the same shape as obs."""
    if obs.ndim == 2:
        return (1 + (null >= obs[:, :, None]).sum(2)) / (null.shape[2] + 1)
    return (1 + (null[:, :, None, :] >= obs[:, :, :, None]).sum(3)) / (null.shape[2] + 1)


def stats3(pV, pS):
    return {"X": -2 * np.log(pV) - 2 * np.log(pS), "XV": -2 * np.log(pV), "XS": -2 * np.log(pS)}


def box_max(M, ac, a0, K0):
    w = np.abs(ac - a0) < 0.02; k = np.abs(np.log10(KG / K0)) < 0.3
    return float(M[np.ix_(w, k)].max()) if w.any() and k.any() else -np.inf


def run(job):
    stage, cls, reg, slab = job; name = f"{stage}_{cls}_{reg}_{slab}"; fj = OUT / f"{name}.json"
    if fj.exists():
        return name, "skip"
    t0 = time.time()
    s, Dmin = R.sample(dict(stage=stage, cls=cls, region=reg, slab=slab))
    info = dict(name=name, N=int(len(s)))
    sp = spins(); hs = s.number.isin(sp.index).values
    if len(s) < 60 or hs.sum() < 30:
        info["status"] = "too_few"; _w(fj, info); return name, "too_few"
    a, D = s.a.values, s.D.values; aS, DS_ = a[hs], D[hs]; rS = (sp.loc[s.number.values[hs]].values < 0).astype(float)
    a0, a1, _ = R.REGIONS[reg]; ac = np.arange(a0 + 0.005, a1 - 0.0049, 0.004)
    rng = np.random.default_rng(int(hashlib.md5(name.encode()).hexdigest()[:8], 16))
    Vobs = vmap(a, D, ac)
    Vnull = np.stack([vmap(a, rng.permutation(D), ac) for _ in range(NP)], 2)
    Rm = np.column_stack([rS] + [rng.permutation(rS) for _ in range(NP)])
    Sall = smap(aS, DS_, Rm, ac); Sobs, Snull = Sall[:, :, 0], Sall[:, :, 1:]
    T = stats3(pvals(Vobs, Vnull), pvals(Sobs, Snull))
    # global thresholds from paired permutation replicas (each replica against the full null set)
    pVr = pvals(Vnull, Vnull); pSr = pvals(Snull, Snull)
    rep = stats3(pVr, pSr); thr = {k: float(np.quantile(v.reshape(-1, NP).max(0), 0.95)) for k, v in rep.items()}
    gmax = {k: v.reshape(-1, NP).max(0) for k, v in rep.items()}
    info.update(status="done", N_spin=int(hs.sum()), thr=thr)
    pV = CLASS_PV = R.CLASS_PV[cls]
    if stage == "A":
        env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv"); s0, s1 = R.SLABS[reg][slab]
        env = env[(env.n >= 100) & (env.ac > ac[0]) & (env.ac < ac[-1]) & (env.s0 >= s0) & (env.s0 < s1)]
        rec = []
        for _, e in env.iterrows():
            K = vs.C_to_K(e.Cenv, pV); row = dict(name=e["name"], ac=float(e.ac), K=float(K))
            for k in T:
                row[k] = box_max(T[k], ac, e.ac, K) >= thr[k]
                row[k + "_shift"] = float(np.mean([box_max(T[k], ac, e.ac + d, K) >= thr[k] for d in (-0.05, 0.05) if ac[0] < e.ac + d < ac[-1]] or [np.nan]))
            rec.append(row)
        info["recovery"] = rec
    else:
        # blind peaks of the joint map
        prof = T["X"].max(1); pk = []
        for i in np.argsort(prof)[::-1]:
            if all(abs(ac[i] - ac[j]) >= 0.03 for j in pk):
                pk.append(i)
            if len(pk) >= 8:
                break
        info["peaks"] = [dict(ac=round(float(ac[i]), 3), K=float(KG[int(np.argmax(T['X'][i]))]), X=round(float(prof[i]), 2),
                              p=float(np.mean(gmax["X"] >= prof[i]))) for i in pk]
        # injections
        f_spin = hs.mean(); inj = []
        for n in (60, 120):
            for gyr in (2, 4):
                for _ in range(NI):
                    acT = rng.uniform(ac[0] + 0.03, ac[-1] - 0.03); K = float(vs.C_to_K(gyr * 1e-4 * (2.5 / acT) ** 2, pV))
                    ai, Di = vs.inject_family(rng, acT, K, n, Dmin, R.DMAX)
                    keep = (ai > a0 - 0.05) & (ai < a1 + 0.05) & (Di <= R.DMAX); ai, Di = ai[keep], Di[keep]
                    has = rng.random(len(ai)) < f_spin
                    ri = (rng.random(has.sum()) < np.where(ai[has] < acT, 0.66, 0.34)).astype(float)
                    Vi = vmap(np.r_[a, ai], np.r_[D, Di], ac)
                    Si = smap(np.r_[aS, ai[has]], np.r_[DS_, Di[has]], np.r_[rS, ri][:, None], ac)[:, :, 0]
                    Ti = stats3(pvals(Vi, Vnull), pvals(Si, Snull))
                    row = dict(n=n, gyr=gyr, ac=float(acT), K=K)
                    for k in T:
                        row[k] = box_max(Ti[k], ac, acT, K) >= thr[k]; row[k + "_base"] = box_max(T[k], ac, acT, K) >= thr[k]
                    inj.append(row)
        info["injections"] = inj
    info["seconds"] = round(time.time() - t0, 1); _w(fj, info)
    return name, f"done {info['seconds']}s N={len(s)} Nspin={int(hs.sum())}"


def _w(f, d):
    tmp = f.with_suffix(".tmp"); tmp.write_text(json.dumps(d, indent=1, default=float)); os.replace(tmp, f)


def report():
    import spin_attrib as SA
    from scipy import stats
    out = []
    def P(*x):
        s = " ".join(map(str, x)); print(s); out.append(s)
    J = [json.loads(f.read_text()) for f in sorted(OUT.glob("*.json"))]
    A = [r | {"sample": j["name"]} for j in J if j["name"].startswith("A_") and j.get("status") == "done" for r in j["recovery"]]
    A = pd.DataFrame(A)
    P(f"STAGE A: {len(A)} census families")
    for k in ("X", "XV", "XS"):
        P(f"   {k:2s} recovered {A[k].mean():.2f}   shifted {A[k + '_shift'].mean():.2f}")
    I = pd.DataFrame([r | {"sample": j["name"]} for j in J if j["name"].startswith("B_") and j.get("status") == "done" for r in j["injections"]])
    P(f"\nINJECTIONS ({len(I)}; excess efficiency = det - baseline), belt average over samples:")
    for (n, g), h in I.groupby(["n", "gyr"]):
        P(f"   N={n:3d} {g} Gyr: " + "  ".join(f"{k} {h[k].mean() - h[k + '_base'].mean():+.2f}" for k in ("X", "XV", "XS")))
    h = I[(I.n == 60) & (I.gyr == 4)]
    e = {k: h[k].mean() - h[k + "_base"].mean() for k in ("X", "XV", "XS")}
    P(f"   usefulness rule (4 Gyr, N=60): joint {e['X']:+.2f} vs best single {max(e['XV'], e['XS']):+.2f} -> "
      f"{'USEFUL' if e['X'] - max(e['XV'], e['XS']) >= 0.05 else 'NOT useful'}")
    P("   per sample, 4 Gyr N=60 / N=120 joint excess:")
    for smp, g in I[I.gyr == 4].groupby("sample"):
        P(f"      {smp:22s} " + "  ".join(f"N={n}: {x.X.mean() - x.X_base.mean():+.2f}" for n, x in g.groupby("n")))
    F = SA.family_vertices()
    from catalog import family_table
    pv = family_table().set_index("fin").pV
    F["fam_cls"] = [("any" if pv.get(f, -1) <= 0 else ("dark" if pv.get(f) < 0.12 else "bright")) for f in F.fin]
    E = pd.read_csv(ROOT / "results" / "spin_scan_edge" / "ALL.csv")
    P("\nSTAGE B joint peaks with global p < 0.05:")
    rows = []
    for j in J:
        if not j["name"].startswith("B_") or j.get("status") != "done":
            continue
        _, cls, reg, slab = j["name"].split("_"); s0, s1 = R.SLABS[reg][slab]; a0, a1, _ = R.REGIONS[reg]
        for p in j["peaks"]:
            if p["p"] < 0.05:
                lab = SA.label(p["ac"], s0, s1, a0, a1, F, cls)
                edge = bool(((E.cls == cls) & (np.abs(E.ac - p["ac"]) <= 0.02)).any())
                rows.append(dict(sample=j["name"], ac=p["ac"], K=round(p["K"], 2), X=p["X"], p=p["p"], label=lab, edge_null_step=edge,
                                 age_gyr=round(float(vs.age_gyr(p["K"], R.CLASS_PV[cls], p["ac"])), 2)))
    B = pd.DataFrame(rows)
    if len(B):
        P(B.to_string(index=False))
        B["kind"] = B.label.str.split(":").str[0]
        P(f"   labels: {B.kind.value_counts().to_dict()}; unattributed AND surviving edge null: "
          f"{int(((B.kind == 'UNATTRIBUTED') & B.edge_null_step).sum())}")
    B.to_csv(ROOT / "results" / "joint_candidates.csv", index=False)
    (ROOT / "results" / "joint_detector.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if "--report" in sys.argv:
        report(); sys.exit()
    jobs = [(st, cls, reg, slab) for st in "AB" for cls in ("dark", "bright") for reg in R.SLABS for slab in R.SLABS[reg]]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as pool:
        for r in pool.imap_unordered(run, jobs):
            print(time.strftime("%F %T"), *r, flush=True)
    print("ALL DONE", flush=True)
