"""Attribute spin-step peaks (src/spin_scan.py) and measure the chance rates of each attribution.

Defined after the spin_scan stage A/B runs (so: post-hoc), but BEFORE looking at which stage-B peaks
end up unattributed:
 * Family spin vertices: for every census family with >= 20 spin members (|beta| >= 15), fit the
   spin-step vertex on its own members (same Bernoulli step, a_c scanned +-0.10 au around the
   envelope vertex, K free), with a 100-sample bootstrap; tolerance = max(0.015, 2 * bootstrap sigma).
 * Resonance steps: Yarkovsky drift into a mean-motion resonance removes prograde bodies just inside
   it and retrograde ones just outside, which also makes a retro-in / pro-out step.  Strong MMRs:
   7:2 2.256, 10:3 2.332, 3:1 2.502, 8:3 2.705, 5:2 2.824, 7:3 2.957, 9:4 3.030, 11:5 3.075, 2:1 3.278;
   tolerance 0.02 au.  Region edges (within 0.015 au of the scanned region bounds) are flagged too.
 * Class match (added after the first run showed a dark-sample step labelled 'Vesta'): a family can
   explain a step only in a sample of its own albedo class (census pV < 0.12 -> dark, >= 0.12 -> bright;
   pV unknown -> either).
 * Excess test: expected number of UNATTRIBUTED peaks = sum over peaks of their sample's chance
   unattributed rate; Poisson p of the observed count.
 * Labels for each peak with p_global < 0.05: halo:<family> (spin vertex within tolerance and the
   family's sin i centre in the slab +-0.03) > resonance > edge > UNATTRIBUTED.
 * Chance rates: the same labelling at 2000 random a_c per sample.
 * Stage-A recovery: a spin-vertex family (sin i centre in the slab) is recovered if a stage-A peak
   with p < 0.05 lies within its tolerance; chance = the same test at shifted positions (+-0.05 au).
Output: results/spin_scan/family_spin_vertices.csv, results/spin_scan/attributed_<stage>.csv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS, run_scan as R, spin_scan as SS

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "spin_scan"
RES = {"7:2": 2.256, "10:3": 2.332, "3:1": 2.502, "8:3": 2.705, "5:2": 2.824, "7:3": 2.957, "9:4": 3.030,
       "11:5": 3.075, "2:1": 3.278}
rng = np.random.default_rng(5)


def step_fit(a, D, r, grid):
    S = SS.stat_maps(a, D, r[:, None], grid)[:, :, 0]
    i, k = np.unravel_index(np.argmax(S), S.shape)
    return grid[i], SS.KG[k], S[i, k]


def family_vertices():
    f = ROOT / "results" / "spin_scan" / "family_spin_vertices.csv"
    if f.exists():
        return pd.read_csv(f)
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "D", "number", "fin", "sini"])
    m = m.merge(DS.load_spins(), on="number"); m = m[(np.abs(m.beta) >= 15) & m.fin.notna() & m.D.notna()]
    env = pd.read_csv(ROOT / "results" / "known_family_envelopes.csv").set_index("fin")
    rows = []
    for fin, g in m.groupby("fin"):
        if len(g) < 20 or fin not in env.index:
            continue
        e = env.loc[fin]; grid = np.arange(e.ac - 0.10, e.ac + 0.1001, 0.002)
        a, D, r = g.a.values, g.D.values, (g.beta.values < 0).astype(float)
        ac, K, S = step_fit(a, D, r, grid)
        if not np.isfinite(S) or S <= 0:
            continue
        bs = []
        for _ in range(100):
            j = rng.integers(0, len(g), len(g)); x = step_fit(a[j], D[j], r[j], grid[::2])
            if np.isfinite(x[2]):
                bs.append(x[0])
        sig = float(np.std(bs)) if len(bs) > 10 else np.nan
        rows.append(dict(fin=int(fin), name=e["name"], n_spin=len(g), ac_env=round(e.ac, 3), ac_spin=round(ac, 3),
                         K_spin=round(K, 3), S=round(S, 1), sigma=round(sig, 4), tol=round(max(0.015, 2 * sig), 4),
                         s0=e.s0))
        print(e["name"], len(g), round(ac, 3), round(sig, 3), flush=True)
    F = pd.DataFrame(rows); F.to_csv(f, index=False); return F


def label(ac, s0, s1, a0, a1, F, cls=None):
    h = F[(np.abs(F.ac_spin - ac) <= F.tol) & (F.s0 >= s0 - 0.03) & (F.s0 < s1 + 0.03)]
    if cls is not None:
        h = h[(h.fam_cls == cls) | (h.fam_cls == "any")]
    if len(h):
        return "halo:" + ";".join(h.sort_values("n_spin", ascending=False).name.astype(str))
    r = min(RES.items(), key=lambda kv: abs(kv[1] - ac))
    if abs(r[1] - ac) <= 0.02:
        return "resonance:" + r[0]
    if min(abs(ac - a0), abs(ac - a1)) <= 0.015:
        return "edge"
    return "UNATTRIBUTED"


if __name__ == "__main__":
    F = family_vertices()
    from catalog import family_table
    pv = family_table().set_index("fin").pV
    F["fam_cls"] = [("any" if pv.get(f, -1) <= 0 else ("dark" if pv.get(f) < 0.12 else "bright")) for f in F.fin]
    print(f"{len(F)} families with spin vertices; median |ac_spin - ac_env| = {np.median(np.abs(F.ac_spin - F.ac_env)):.3f} au;"
          f" median tolerance {F.tol.median():.3f}")
    for st in ("A", "B"):
        T = pd.read_csv(OUT / f"{st}.csv"); T = T[T.p_global < 0.05].copy()
        T["label"] = [label(r.ac, *R.SLABS[r.region][r.slab], R.REGIONS[r.region][0], R.REGIONS[r.region][1], F, r.cls) for r in T.itertuples()]
        T["kind"] = T.label.str.split(":").str[0]
        ch = {}
        for smp, g in T.groupby("sample"):
            r0 = g.iloc[0]; s0, s1 = R.SLABS[r0.region][r0.slab]; a0, a1 = R.REGIONS[r0.region][:2]
            L = pd.Series([label(x, s0, s1, a0, a1, F, r0.cls).split(":")[0] for x in rng.uniform(a0, a1, 2000)])
            ch[smp] = L.value_counts(normalize=True)
        C = pd.DataFrame(ch).T.fillna(0)
        T.to_csv(OUT / f"attributed_{st}.csv", index=False)
        print(f"\n== stage {st}: {len(T)} peaks p<0.05; labels:", T.kind.value_counts().to_dict())
        print("   chance label rates at random a_c (mean over samples):", C.mean().round(2).to_dict())
        from scipy import stats as _st
        for kind in ("UNATTRIBUTED", "halo", "resonance"):
            exp = float(sum(C.loc[x].get(kind, 0) for x in T["sample"]))
            obs = int((T.kind == kind).sum())
            P_hi = _st.poisson.sf(obs - 1, exp); P_lo = _st.poisson.cdf(obs, exp)
            print(f"   {kind:13s} observed {obs:3d}  expected by chance {exp:5.1f}  P(>=obs) {P_hi:.3g}  P(<=obs) {P_lo:.3g}")
        if st == "B":
            print(T[T.kind == "UNATTRIBUTED"].sort_values("p_global")[["sample", "ac", "K", "S", "p_global"]].to_string(index=False))
            print(T[T.kind == "halo"][["sample", "ac", "S", "label"]].to_string(index=False))
    # stage-A recovery of spin-vertex families
    A = pd.read_csv(OUT / "A.csv"); A = A[A.p_global < 0.05]
    rec, sh = [], []
    for f in F.itertuples():
        hits = A[[(R.SLABS[r.region][r.slab][0] - 0.03 <= f.s0 < R.SLABS[r.region][r.slab][1] + 0.03) and
                  R.REGIONS[r.region][0] <= f.ac_spin <= R.REGIONS[r.region][1] for r in A.itertuples()]]
        rec.append(bool((np.abs(hits.ac - f.ac_spin) <= f.tol).any()))
        sh.append(np.mean([bool((np.abs(hits.ac - (f.ac_spin + d)) <= f.tol).any()) for d in (-0.05, 0.05)]))
    F["recovered_A"] = rec
    print(f"\nstage-A recovery of {len(F)} spin-vertex families: {np.mean(rec):.0%}  (shifted +-0.05 au: {np.mean(sh):.0%});"
          f" families with >= 50 spins: {F[F.n_spin >= 50].recovered_A.mean():.0%} of {(F.n_spin >= 50).sum()}")
    F.to_csv(OUT / "family_spin_vertices.csv", index=False)
