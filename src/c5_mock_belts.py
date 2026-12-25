"""C5 (PLAN.md §9g, pre-registered 2026-12-25): born-big vs born-small mock belts through the idea-6 statistic.

Born small (BS): idea 6's ghost-free belt (real a, sizes permuted, spins from the edge-sorting model).
Born big (BB): all N sample bodies are fragments of k = ceil(N / n) ancient families (n in 60/120/240),
sizes = the real sizes permuted, members at |a - a_c| = (K/D) U^0.35 inside the region (outside -> redrawn),
spins retrograde with p 0.66 inside a_c / 0.34 outside. Ages: BB-old 3.5-4.5 Gyr, BB-wide 2.0-4.5 Gyr.
40 sims per scenario per sample. Resumable: one JSON per sample in results/c5/.
Usage: c5_mock_belts.py [NPROC]   |   c5_mock_belts.py --report
"""
import hashlib, json, os, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs, run_scan as R, delbo_spin as DS, edge_sorting as ES
import forward_ghosts as FG

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "c5"; OUT.mkdir(parents=True, exist_ok=True)
NSIM = 40; NS = (60, 120, 240); AGES = {"old": (3.5, 4.5), "wide": (2.0, 4.5)}
# POST HOC robustness (added 2026-12-25 after the pre-registered verdict): blurred Vs -- members fill the V uniformly
# (conc = 1 instead of 0.35) and each member's K is scattered by a lognormal factor (sigma 0.5), mimicking YORP
# cycling, initial-velocity spread and dynamical diffusion. Selected with --blur; output in results/c5_blur/.
BLUR = "--blur" in sys.argv
CONC, KSIG = (1.0, 0.5) if BLUR else (0.35, 0.0)
if BLUR:
    OUT = ROOT / "results" / "c5_blur"; OUT.mkdir(parents=True, exist_ok=True)
# PLAN §9h (pre-registered 2026-12-25): physical Vs from the YORP-cycle ageing model (src/v_blur.py).
# --phys TAU0 [--diff]; output in results/c5_phys<TAU0>[_diff]/.
PHYS = float(sys.argv[sys.argv.index("--phys") + 1]) if "--phys" in sys.argv else None
# PLAN §9j: --yorp P0 -> each fragment draws its own tau0 from the 12 measured-YORP values (rotation scale P0 hours)
YORP = float(sys.argv[sys.argv.index("--yorp") + 1]) if "--yorp" in sys.argv else None
if YORP is not None:
    PHYS = 0.0
DIFF = "--diff" in sys.argv
CORE = "--core" in sys.argv   # PLAN §9i: big-parent ejection core, V_EJ = 118 m/s (100-km parent)
TAG = ""
if PHYS is not None:
    import v_blur as VB
    TAG = (f"_yorp{YORP:g}h" if YORP is not None else f"_phys{int(PHYS)}") + f"{'_diff' if DIFF else ''}{'_core' if CORE else ''}"
    TAU_EMP = VB.tau0_emp(YORP).tau0.values if YORP is not None else None
    OUT = ROOT / "results" / f"c5{TAG}"; OUT.mkdir(parents=True, exist_ok=True)
elif BLUR:
    TAG = "_blur"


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
    rng = np.random.default_rng(int(hashlib.md5(("c5" + name).encode()).hexdigest()[:8], 16))
    zlo, zhi = FG.ZONE[reg]; EZ = ES.edge_zones(aS, DS_, zlo, zhi)
    best = max(range(len(EZ)), key=lambda c: sum(ES.ll(rS[EZ[c] == j].sum(), (EZ[c] == j).sum()) for j in range(3)))
    pz = np.array([rS[EZ[best] == j].mean() if (EZ[best] == j).any() else 0.5 for j in range(3)]); pr = pz[EZ[best]]
    N = len(a)

    def born_small():
        D_bg = rng.permutation(D); r_bg = (rng.random(len(aS)) < pr).astype(float)
        return FG.raw_T(a, D_bg, aS, D_bg[hs], r_bg, ac)

    def born_big(n, ages):
        k = int(np.ceil(N / n)); Dp = rng.permutation(D); fam = np.arange(N) % k
        A = np.empty(N); R_ = np.empty(N)
        for j in range(k):
            idx = np.where(fam == j)[0]
            acT = rng.uniform(a0, a1); gyr = rng.uniform(*ages)
            K = float(vs.C_to_K(gyr * 1e-4 * (2.5 / acT) ** 2, pV))
            if PHYS is not None:
                ai, rr = VB.displace(rng, acT, Dp[idx], gyr, pV, rng.choice(TAU_EMP, len(idx)) if YORP is not None else PHYS, DIFF, vej=118.0 if CORE else VB.VEJ)
                for _ in range(1000):   # redraw members that land outside the region (as §9g)
                    bad = ~((ai > a0) & (ai < a1))
                    if not bad.any():
                        break
                    ai[bad], rr[bad] = VB.displace(rng, acT, Dp[idx][bad], gyr, pV, rng.choice(TAU_EMP, int(bad.sum())) if YORP is not None else PHYS, DIFF, vej=118.0 if CORE else VB.VEJ)
                else:
                    ai[bad] = rng.uniform(a0, a1, bad.sum())
                A[idx] = ai; R_[idx] = rr.astype(float)
                continue
            for i in idx:
                for _ in range(1000):   # redraw members that land outside the region
                    x = rng.uniform(0, 1) ** CONC; Ki = K * (np.exp(rng.normal(0, KSIG)) if KSIG else 1.0); ai = acT + rng.choice([-1, 1]) * Ki / Dp[i] * x
                    if a0 < ai < a1:
                        break
                else:
                    ai = rng.uniform(a0, a1)
                A[i] = ai; R_[i] = float(rng.random() < (0.66 if ai < acT else 0.34))
        h = rng.random(N) < f_spin
        return FG.raw_T(A, Dp, A[h], Dp[h], R_[h], ac)

    res = dict(name=name, status="done", N=int(N), N_spin=int(hs.sum()), real=FG.raw_T(a, D, aS, DS_, rS, ac),
               bs=[born_small() for _ in range(NSIM)], bb={})
    for an, ages in AGES.items():
        for n in NS:
            res["bb"][f"{an}_{n}"] = [born_big(n, ages) for _ in range(NSIM)]
    res["seconds"] = round(time.time() - t0, 1)
    tmp = fj.with_suffix(".tmp"); tmp.write_text(json.dumps(res)); os.replace(tmp, fj)
    return name, f"done {res['seconds']}s"


def report():
    out = []; rows = []
    def P(*x):
        t = " ".join(map(str, x)); print(t); out.append(t)
    for f in sorted(OUT.glob("*.json")):
        d = json.loads(f.read_text())
        if d.get("status") != "done":
            P(f"{d['name']:20s} too few"); continue
        S0 = np.array(d["bs"]); mu, sd = S0.mean(0), S0.std(0) + 1e-9
        norm = lambda X: ((np.atleast_2d(X) - mu) / sd).sum(1)
        Tr = float(norm(np.array(d["real"]))[0]); Tbs = norm(S0); q90 = np.quantile(Tbs, 0.9)
        row = dict(sample=d["name"], N=d["N"], T_real=round(Tr, 2), p_BS_ge_real=float(np.mean(Tbs >= Tr)))
        for key, v in d["bb"].items():
            Tbb = norm(np.array(v))
            row[f"pow_{key}"] = float(np.mean(Tbb > q90)); row[f"pBB_le_real_{key}"] = float(np.mean(Tbb <= Tr))
            row[f"medT_{key}"] = round(float(np.median(Tbb)), 1)
        rows.append(row)
    T = pd.DataFrame(rows); T.to_csv(ROOT / "results" / f"c5_mock_belts{TAG}.csv", index=False)
    keys = [k for k in T.columns if k.startswith("pow_")]
    P("Power = P(T_BB > 90th pct of T_BS); excl = P(T_BB <= T_real) (born big excluded at 90% if <= 0.10)\n")
    P(T[["sample", "N", "T_real", "p_BS_ge_real"] + keys].round(2).to_string(index=False))
    P("\nP(T_BB <= T_real):")
    P(T[["sample"] + [k for k in T.columns if k.startswith("pBB_le_real_")]].round(2).to_string(index=False))
    P("\nmedian T_BB:")
    P(T[["sample", "T_real"] + [k for k in T.columns if k.startswith("medT_")]].to_string(index=False))
    P("\nVERDICT per variant (discriminating = power >= 0.8; disfavoured = discriminating AND P(T_BB <= T_real) <= 0.10):")
    for k in keys:
        v = k[4:]; disc = T[k] >= 0.8; excl = T[f"pBB_le_real_{v}"] <= 0.10
        P(f"  BB-{v}: discriminating in {int(disc.sum())}/{len(T)} samples; born big disfavoured in "
          f"{int((disc & excl).sum())}: {', '.join(T['sample'][disc & excl]) or 'none'}")
    (ROOT / "results" / f"c5_mock_belts{TAG}.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if "--report" in sys.argv:
        report(); sys.exit()
    jobs = [(c, r, s) for c in ("dark", "bright") for r in R.SLABS for s in R.SLABS[r]]
    np_ = [x for i, x in enumerate(sys.argv[1:], 1) if x.isdigit() and sys.argv[i - 1] not in ("--phys", "--yorp")]
    with Pool(int(np_[0]) if np_ else 6) as pool:
        for r in pool.imap_unordered(run, jobs):
            print(time.strftime("%F %T"), *r, flush=True)
    print("ALL DONE", flush=True)
