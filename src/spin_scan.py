"""Blind spin-step search: a family detector based on the Yarkovsky spin-sense divergence.

Inside a family's V, members inward of the vertex (a < a_c) are mostly retrograde and members outward
are mostly prograde.  This statistic uses spin sense, not the size distribution, so it is independent of
the V-shape (1/D) scan and of WISE incompleteness.

PRE-REGISTERED (2026-12-19, before running):
  Spins    : Durech DR3/Lowell/ATLAS (src/delbo_spin.load_spins), |beta| >= 15 deg, consistent sign.
  Samples  : dark (pV<0.12, not Sd) and bright (pV>=0.12) x the run_scan regions x inclination slabs,
             D <= 100 km.  Stage A = all bodies; stage B = non-family (outside every known V envelope).
  Statistic: for trial (a_c, K): bodies with |a - a_c| D <= K are split at a_c; Bernoulli step model
             with free retrograde fractions p_in (a < a_c) and p_out (a > a_c) vs one common p;
             S = +dlnL if p_in > p_out (Yarkovsky sense), else -dlnL.  Requires >= 5 bodies per side.
             Grid: a_c every 0.004 au inside the region (+-0.01 margin), K = 12 log-spaced 0.15-3 au km.
  Null     : 500 random permutations of the spin signs within the sample (keeps a, D); global p of the
             map maximum; peaks = local maxima in a_c (max over K) separated by >= 0.03 au, each with its
             own global p (fraction of null maxima >= peak S).
  Stage A validation: a peak 'matches' a known family if a census family (n >= 100, sin i centre in
             the slab) has its envelope vertex within 0.03 au.  Chance rate: the same match test at random
             a_c.  Stage B candidates: peaks with global p < 0.05 that match NO known family
             (also reported: the ones that do -> halos).
  Multiplicity: 14 samples per stage; a stage-B candidate is significant overall if p < 0.05/14.
Output: results/spin_scan/<stage>.csv (peaks), results/spin_scan/maps_<stage>.npz
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS, run_scan as R

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "spin_scan"; OUT.mkdir(parents=True, exist_ok=True)
KG = np.logspace(np.log10(0.15), np.log10(3.0), 12)
NPERM = 500
env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv")


def load():
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV", "number"])
    m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
    m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
    m = m.merge(DS.load_spins(), on="number")
    return m[(np.abs(m.beta) >= 15) & m.D.notna() & m.pV.notna() & (m.D <= 100)]


def stat_maps(a, D, R_, acg):
    """S for every (a_c, K) and every column of R_ (N x P matrix of 0/1 retrograde flags)."""
    out = np.full((len(acg), len(KG), R_.shape[1]), -np.inf)
    for j, K in enumerate(KG):
        inV = np.abs(a[None, :] - acg[:, None]) * D[None, :] <= K           # G x N
        lo = (inV & (a[None, :] < acg[:, None])).astype(float); hi = (inV & (a[None, :] > acg[:, None])).astype(float)
        nl, nh = lo.sum(1)[:, None], hi.sum(1)[:, None]
        rl, rh = lo @ R_, hi @ R_
        ok = (nl >= 5) & (nh >= 5)
        def L(k, n):
            p = np.clip(np.where(n > 0, k / np.maximum(n, 1), 0.5), 1e-6, 1 - 1e-6)
            return k * np.log(p) + (n - k) * np.log(1 - p)
        dl = L(rl, nl) + L(rh, nh) - L(rl + rh, nl + nh)
        sgn = np.where(rl / np.maximum(nl, 1) > rh / np.maximum(nh, 1), 1.0, -1.0)
        out[:, j, :] = np.where(ok, sgn * dl, -np.inf)
    return out


def peaks(prof, acg, sep=0.03):
    order = np.argsort(prof)[::-1]; sel = []
    for i in order:
        if not np.isfinite(prof[i]) or prof[i] <= 0:
            break
        if all(abs(acg[i] - acg[j]) >= sep for j in sel):
            sel.append(i)
    return sel


def known_near(ac, s0, s1, tol=0.03):
    e = env[(np.abs(env.ac - ac) < tol) & (env.s0 >= s0 - 0.03) & (env.s0 < s1 + 0.03) & (env.n >= 100)]
    return ";".join(e.sort_values("n", ascending=False).name.astype(str))


def run(stage):
    m = load(); rng = np.random.default_rng(42); rows = []; maps = {}
    for cls in ("dark", "bright"):
        for reg, (a0, a1, _) in R.REGIONS.items():
            for slab, (s0, s1) in R.SLABS[reg].items():
                s = m[(m.a > a0) & (m.a < a1) & (m.sini >= s0) & (m.sini < s1)]
                s = s[((s.pV < 0.12) & (s.cls != "Sd")) if cls == "dark" else (s.pV >= 0.12)]
                if stage == "B":
                    s = s[s.kv == 0]
                if len(s) < 30:
                    continue
                a, D = s.a.values, s.D.values; r = (s.beta.values < 0).astype(float)
                acg = np.arange(a0 - 0.01, a1 + 0.0101, 0.004)
                Rm = np.column_stack([r] + [rng.permutation(r) for _ in range(NPERM)])
                Smap = stat_maps(a, D, Rm, acg)                       # G x K x (1+P)
                real = Smap[:, :, 0]; nullmax = Smap[:, :, 1:].reshape(-1, NPERM).max(0)
                prof = real.max(1); kbest = real.argmax(1)
                name = f"{stage}_{cls}_{reg}_{slab}"; maps[name] = real
                # chance rate of the 'known family within 0.03 au' match at random a_c in this sample
                rnd = np.mean([bool(known_near(x, s0, s1)) for x in rng.uniform(a0, a1, 200)])
                for i in peaks(prof, acg):
                    p = float(np.mean(nullmax >= prof[i]))
                    if p > 0.2:
                        continue
                    rows.append(dict(sample=name, cls=cls, region=reg, slab=slab, N=len(s), ac=round(acg[i], 3),
                                     K=round(KG[kbest[i]], 3), S=round(float(prof[i]), 2), p_global=p,
                                     known=known_near(acg[i], s0, s1), known_chance_rate=round(rnd, 2)))
                print(name, len(s), "peaks p<0.2:", sum(1 for x in rows if x["sample"] == name), flush=True)
    T = pd.DataFrame(rows); T.to_csv(OUT / f"{stage}.csv", index=False)
    np.savez_compressed(OUT / f"maps_{stage}.npz", **maps)
    return T


if __name__ == "__main__":
    for st in sys.argv[1:] or ["A", "B"]:
        T = run(st)
        print(f"\n== stage {st}: peaks with global p < 0.05 ==")
        print(T[T.p_global < 0.05].sort_values("p_global").to_string(index=False))
