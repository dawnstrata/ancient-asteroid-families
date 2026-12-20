"""N-body + Yarkovsky-drift test of the Cybele spin-sense anomaly (REBOUND 4.4.10 + REBOUNDx 4.4.1).

PRE-REGISTERED (2026-12-20, before running):
  Question: can the real resonance structure of the Cybele zone (2:1, 7:4, 5:3, weaker MMRs, secular
  resonances from Jupiter + Saturn) turn Yarkovsky drift into the observed sharp spin-sense step at
  3.41-3.43 au (retrograde inward, prograde outward), which a 1-D two-edge model cannot (lnL -99.7
  against a step model's -77.1)?
  Setup: Sun, Jupiter, Saturn (J2000-like elements); WHFast, dt = 0.25 yr; units yr/au/Msun.
    800 test particles: osculating a uniform 3.20-3.70, e uniform 0.02-0.15, i uniform 0-15 deg, random
    angles.  Half retrograde (inward drift), half prograde.  Drift via REBOUNDx modify_orbits_forces,
    da/dt = a / tau_a, with a per-particle nominal speed v_p log-uniform in [0.002, 0.03] au/Myr
    (accelerated ~100-1000x over real 5-50 km bodies; standard practice, with the caveat that fast
    crossing weakens capture in weak resonances).  Two runs with the same nominal-drift range:
      FAST T = 20 Myr  (v_p as above)       SLOW T = 60 Myr  (v_p / 3)
    Removal: e > 0.4 or a outside 2.9-4.1 au.
    Snapshots every 0.5 Myr: the mean of 10 osculating a samples over 10 kyr (proxy for proper a) and
    the nominal accumulated drift d = v_p t.
  Comparison with data (non-family Cybele spin bodies, |beta| >= 15, sin i < 0.30, 3.278-3.579,
    N = 161): each body's nominal drift d_i = 5.5e-4 (1.3/rho) / D_i * |sin beta_i| * T_real (au).
    Grid: rho in {1.0, 1.3, 1.8, 2.5}, T_real in {2, 3, 4.5} Gyr.  P_i = retrograde share (Laplace)
    of particle-snapshots with |a - a_i| < 0.015 and d within a factor 1.3 of d_i (pooled over
    snapshots).  lnL = sum over bodies.
  Verdict: N-body best lnL >= -80  -> the resonance structure explains the anomaly;
           <= -92                  -> the anomaly stands (dynamics do not explain it);
           in between              -> undecided.
  The FAST and SLOW runs are compared to show whether the acceleration matters.
Deviation (2026-12-20, before any results): dt = 0.5 yr (24 steps per Jupiter orbit, 12 per Cybele
  orbit) instead of 0.25, and the 800 particles split into 8 independent chunks (test particles do not
  interact), to make the runs ~1.5 h instead of ~25 h.
Usage: caffeinate -i .venv/bin/python src/cybele_nbody.py run [workers]   (resumable, checkpoint every 1 Myr)
       .venv/bin/python src/cybele_nbody.py compare
Output: results/nbody/<run>.npz, results/cybele_nbody.txt
"""
import os, sys, time
from pathlib import Path
import numpy as np, pandas as pd
import rebound, reboundx

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "nbody"; OUT.mkdir(parents=True, exist_ok=True)
CK = ROOT / "ledger" / "nbody"; CK.mkdir(parents=True, exist_ok=True)
NP, DT, NCH = 800, 0.5, 8
RUNS = {"FAST": dict(T=20.0, slow=1.0), "SLOW": dict(T=60.0, slow=3.0)}


def build(run, chunk):
    rng = np.random.default_rng(42)
    sim = rebound.Simulation(); sim.units = ("yr", "AU", "Msun")
    sim.add(m=1.0)
    sim.add(m=9.5458e-4, a=5.2026, e=0.0484, inc=np.radians(1.304), Omega=np.radians(100.47), omega=np.radians(273.87), M=np.radians(20.0))
    sim.add(m=2.8582e-4, a=9.5549, e=0.0555, inc=np.radians(2.486), Omega=np.radians(113.66), omega=np.radians(339.39), M=np.radians(317.0))
    sim.N_active = 3; sim.testparticle_type = 0
    a0 = rng.uniform(3.20, 3.70, NP); e0 = rng.uniform(0.02, 0.15, NP); i0 = np.radians(rng.uniform(0, 15, NP))
    sgn = np.where(np.arange(NP) % 2 == 0, -1.0, 1.0)
    v = np.exp(rng.uniform(np.log(0.002), np.log(0.03), NP)) / RUNS[run]["slow"]       # au/Myr
    for k in range(NP):
        if (k // 2) % NCH != chunk:
            continue
        sim.add(a=a0[k], e=e0[k], inc=i0[k], Omega=rng.uniform(0, 2 * np.pi), omega=rng.uniform(0, 2 * np.pi), M=rng.uniform(0, 2 * np.pi), hash=k + 1)
    sim.integrator = "whfast"; sim.dt = DT; sim.move_to_com()
    return sim, sgn, v


def attach(sim, sgn, v):
    rx = reboundx.Extras(sim); f = rx.load_force("modify_orbits_forces"); rx.add_force(f)
    for p in sim.particles[3:]:
        k = p.hash.value - 1
        p.params["tau_a"] = sgn[k] * p.a / (v[k] * 1e-6)      # da/dt = a / tau_a  (yr)
    return rx


def run(job):
    name, chunk = job
    cfg = RUNS[name]; ck = CK / f"{name}_{chunk}.bin"; st = CK / f"{name}_{chunk}_snap.npz"
    if (OUT / f"{name}_{chunk}.npz").exists():
        return f"{name}_{chunk} skip"
    sim0, sgn, v = build(name, chunk)
    if ck.exists() and st.exists():
        sim = rebound.Simulation(str(ck)); S = dict(np.load(st, allow_pickle=True)); snaps = list(S["snaps"])
    else:
        sim, snaps = sim0, []
    rx = attach(sim, sgn, v)
    t_end = cfg["T"] * 1e6
    while sim.t < t_end - 1:
        target = min(sim.t + 1e6, t_end)
        while sim.t < target - 1:
            nxt = sim.t + 5e5 - 1e4
            sim.integrate(nxt, exact_finish_time=0)
            acc = np.zeros(sim.N); hs = None
            for _ in range(10):
                sim.integrate(sim.t + 1e3, exact_finish_time=0)
                ps = sim.particles[3:]
                hs = np.array([p.hash.value - 1 for p in ps]); acc = acc[:len(hs)] + np.array([p.a for p in ps])
            ps = sim.particles[3:]
            e = np.array([p.e for p in ps]); abar = acc / 10
            snaps.append(np.column_stack([np.full(len(hs), sim.t / 1e6), hs, abar, e]))
            bad = [p.hash for p, ee, aa in zip(ps, e, abar) if ee > 0.4 or aa < 2.9 or aa > 4.1 or not np.isfinite(aa)]
            for h in bad:
                sim.remove(hash=h)
        tmp = CK / f".{name}_{chunk}.tmp.bin"; sim.save_to_file(str(tmp)); os.replace(tmp, ck)
        tmp = CK / f".{name}_{chunk}_snap.tmp.npz"; np.savez(tmp, snaps=np.array(snaps, dtype=object)); os.replace(tmp, st)
        print(time.strftime("%F %T"), name, chunk, f"t = {sim.t / 1e6:.1f} Myr, survivors {sim.N - 3}", flush=True)
    A = np.vstack(snaps)
    tmp = OUT / f".{name}_{chunk}.tmp.npz"
    np.savez(tmp, t=A[:, 0], k=A[:, 1].astype(int), a=A[:, 2], e=A[:, 3], sgn=sgn, v=v); os.replace(tmp, OUT / f"{name}_{chunk}.npz")
    return f"{name}_{chunk} DONE"


def compare():
    sys.path.insert(0, str(Path(__file__).parent)); import delbo_spin as DS
    out = []
    def P(*x):
        s = " ".join(map(str, x)); print(s, flush=True); out.append(s)
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "H", "D", "number"])
    m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
    z = m[(m.a > 3.278) & (m.a < 3.579) & (m.sini < 0.30) & (m.kv == 0)].copy()
    z["Dz"] = np.where(z.D.notna(), z.D, 1329 / np.sqrt(0.06) * 10 ** (-z.H / 5))
    s = z.merge(DS.load_spins(), on="number"); s = s[(np.abs(s.beta) >= 15) & (s.Dz <= 100)]
    ao, Do, ro = s.a.values, s.Dz.values, (s.beta.values < 0).astype(float); co = np.abs(np.sin(np.radians(s.beta.values)))
    P(f"N bodies = {len(s)}; reference lnL: step model -77.09, 1-D edge model -99.70, constant p -111.57")
    for name in RUNS:
        fs = sorted(OUT.glob(f"{name}_*.npz"))
        if len(fs) < NCH:
            P(name, f"only {len(fs)} of {NCH} chunks"); continue
        Zs = [np.load(f) for f in fs]
        t = np.concatenate([Z["t"] for Z in Zs]); k = np.concatenate([Z["k"] for Z in Zs]); a = np.concatenate([Z["a"] for Z in Zs])
        sgn_all, v_all = Zs[0]["sgn"], Zs[0]["v"]; sg, v = sgn_all[k], v_all[k]
        d = v * t; retro = sg < 0
        P(f"\n{name}: {len(np.unique(k[t >= t.max() - 0.01]))} survivors of {NP} at {t.max():.0f} Myr")
        best = (-np.inf, None)
        for rho in (1.0, 1.3, 1.8, 2.5):
            for T in (2, 3, 4.5):
                di = 5.5e-4 * (1.3 / rho) / Do * co * T * 1e3
                L = 0.0
                for ai, dd, ri in zip(ao, di, ro):
                    w = (np.abs(a - ai) < 0.015) & (d > dd / 1.3) & (d < dd * 1.3)
                    p = (retro[w].sum() + 1) / (w.sum() + 2)
                    L += ri * np.log(p) + (1 - ri) * np.log(1 - p)
                P(f"   rho {rho:3.1f} T {T:3.1f} Gyr: lnL {L:8.2f}")
                if L > best[0]:
                    best = (L, (rho, T))
        v_ = "EXPLAINS" if best[0] >= -80 else ("ANOMALY STANDS" if best[0] <= -92 else "UNDECIDED")
        P(f"   BEST {name}: rho {best[1][0]}, T {best[1][1]} Gyr, lnL {best[0]:.2f} -> {v_}")
        for dd in (0.03, 0.08, 0.15, 0.25):
            w = (d > dd / 1.3) & (d < dd * 1.3)
            prof = []
            for x in np.arange(3.28, 3.58, 0.03):
                u = w & (a >= x) & (a < x + 0.03)
                prof.append(f"{x:.2f}:{retro[u].mean():.2f}" if u.sum() >= 15 else f"{x:.2f}:--")
            P(f"   retro share at nominal drift {dd:.2f} au: " + "  ".join(prof))
        # survivor density (all drift) vs a, final quarter of the run, to show the resonance structure
        w = t > 0.75 * t.max(); h, e_ = np.histogram(a[w], np.arange(3.20, 3.70, 0.02))
        P("   survivor density (last quarter): " + " ".join(f"{x:.2f}:{n}" for x, n in zip(e_[:-1], h)))
    (ROOT / "results" / "cybele_nbody.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "explore":
        pass
    elif sys.argv[1] == "run":
        from multiprocessing import Pool
        jobs = [(n, c) for n in RUNS for c in range(NCH)]
        with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 8) as pool:
            for r in pool.imap_unordered(run, jobs):
                print(time.strftime("%F %T"), r, flush=True)
        print("ALL DONE", flush=True)
    else:
        compare()


# ---------------- EXPLORATORY (after the pre-registered comparison) ----------------
# The N-body retro-share profiles at nominal drift >~ 0.1 au show a sharp step at 3.40-3.43, where the
# data have it.  The pre-registered per-body drift mapping (d_i from D_i) failed.  Here: ignore D and
# fit ONE drift distance d for all bodies, to separate "shape of the profile" from "size scaling".
def explore():
    sys.path.insert(0, str(Path(__file__).parent)); import delbo_spin as DS
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "H", "D", "number"])
    m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
    z = m[(m.a > 3.278) & (m.a < 3.579) & (m.sini < 0.30) & (m.kv == 0)].copy()
    z["Dz"] = np.where(z.D.notna(), z.D, 1329 / np.sqrt(0.06) * 10 ** (-z.H / 5))
    s = z.merge(DS.load_spins(), on="number"); s = s[(np.abs(s.beta) >= 15) & (s.Dz <= 100)]
    out = ["EXPLORATORY: single drift distance for all bodies (lnL; step model -77.09)"]
    for name in RUNS:
        Zs = [np.load(f) for f in sorted(OUT.glob(f"{name}_*.npz"))]
        t = np.concatenate([Z["t"] for Z in Zs]); k = np.concatenate([Z["k"] for Z in Zs]); a = np.concatenate([Z["a"] for Z in Zs])
        retro = Zs[0]["sgn"][k] < 0; d = Zs[0]["v"][k] * t
        for dd in (0.03, 0.05, 0.08, 0.10, 0.12, 0.15, 0.20):
            w = (d > dd / 1.3) & (d < dd * 1.3); res = []
            for sub, lab in [(np.ones(len(s), bool), "all"), (s.Dz.values < 15, "D<15"), (s.Dz.values >= 15, "D>=15")]:
                L = 0.0
                for ai, ri in zip(s.a.values[sub], (s.beta.values[sub] < 0)):
                    u = w & (np.abs(a - ai) < 0.015); p = (retro[u].sum() + 1) / (u.sum() + 2)
                    L += ri * np.log(p) + (1 - ri) * np.log(1 - p)
                res.append(f"{lab} {L:7.2f}")
            out.append(f"   {name} d = {dd:.2f} au: " + " | ".join(res) + f"   (particle-snapshots {w.sum()})")
    print("\n".join(out)); (ROOT / "results" / "cybele_nbody_explore.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__" and sys.argv[1] == "explore":
    explore()
