"""Feasibility test: blind V-shape scan of the dark (pV < 0.10) inner main belt with WISE diameters.

Stage A (all dark objects): do the strongest peaks coincide with known dark inner-belt families
  (Erigone, Nysa-Polana/Eulalia, Sulamitis, ...)? Reference V for each family = same filter run on its
  catalogued members only (Nesvorny 2026 census membership).
Stage B (known-family members removed, as Delbo et al. 2017 did): is the ~4 Gyr dark primordial family
  (vertex ~2.366 au, K ~ 1.7 au km in our convention) recovered blind?
Controls: size-shuffle (global max z over the full scan, look-elsewhere included); anti-V statistic
  (density *rising* across the border — produced by resonance/edge depletion, not by families).
Injections: synthetic ancient dark families (K = 1.7 au km) in the stage-B catalogue.
Outputs: results/feasibility/.
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs
from catalog import family_table

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "feasibility"; OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261219)
SIDES = ("both", "left", "right")

m = pd.read_parquet(ROOT / "data" / "merged.parquet")
A0, A1 = 2.15, 2.50
reg = m[(m.a > A0) & (m.a < A1) & (m.sini < 0.30) & m.D.notna() & m.pV.notna()]
Dmin, Dmax = 2.0, 100.0
dark = reg[(reg.pV < 0.10) & (reg.D >= Dmin) & (reg.D <= Dmax)].copy()
print(f"inner belt with WISE D: {len(reg)}; dark pV<0.10, {Dmin}-{Dmax} km: {len(dark)}; "
      f"of which in known families: {dark.fin.notna().sum()}")

ac_grid = np.arange(A0 + 0.01, A1 - 0.0099, 0.002)
K_grid = np.logspace(np.log10(0.02), np.log10(3.0), 70)
kw = dict(w=0.40, da_max=0.30, nmin=15)   # w=0.25 misses Erigone (z=3.9); see LOG 2026-12-19


def full_scan(a, D):
    return {s: vs.scan(a, D, ac_grid, K_grid, side=s, **kw) for s in SIDES}


def gmax(res, key="z"):
    return max(np.nanmax(res[s][key]) for s in SIDES)


def shuffle_null(a, D, n):
    zs, za = [], []
    for _ in range(n):
        r = full_scan(a, vs.shuffle_sizes(D, rng))
        zs.append(gmax(r)); za.append(gmax(r, "z_anti"))
    return np.array(zs), np.array(za)


# ---------------- reference Vs from catalogued members ------------------------------------------
ft = family_table().set_index("fin")
ref = []
for fin, n in dark.fin.dropna().astype(int).value_counts().items():
    if n < 25:
        continue
    mem = dark[dark.fin == fin]
    r = vs.scan(mem.a, mem.D, ac_grid, K_grid, side="both", **kw)
    if not np.isfinite(r["z"]).any():
        continue
    i, k = np.unravel_index(np.nanargmax(r["z"]), r["z"].shape)
    row = ft.loc[fin]
    Kcat = vs.C_to_K(row.C0 * 1e-4, row.pV) if row.C0 > 0 and row.pV > 0 else np.nan
    ref.append(dict(fin=int(fin), name=row["name"], n_dark=int(n), ac_mem=round(ac_grid[i], 3),
                    K_mem=round(K_grid[k], 3), z_mem=round(r["z"][i, k], 1), K_cat=round(Kcat, 3),
                    C0=row.C0, age_cat=row.age))
ref = pd.DataFrame(ref).sort_values("n_dark", ascending=False)
ref.to_csv(OUT / "reference_families_dark_inner.csv", index=False)
print("\nReference V's (members only):\n" + ref.to_string(index=False))

GHOST = dict(name="Delbo2017 dark primordial", ac=2.366, K=1.7)


def match(ac, K):
    for _, r in ref.iterrows():
        if abs(ac - r.ac_mem) < 0.02 and abs(np.log10(K / r.K_mem)) < 0.2:
            return r["name"]
    if abs(ac - GHOST["ac"]) < 0.02 and abs(np.log10(K / GHOST["K"])) < 0.2:
        return GHOST["name"]
    return "-"


def table(res, zmin, top=8, key="z"):
    rows = []
    for s in SIDES:
        for ac, K, z, nin, nout in vs.peaks(res[s], zmin=zmin, top=top, key=key):
            rows.append(dict(side=s, ac=round(ac, 3), K=round(K, 3), z=round(z, 2), Nin=int(nin),
                             Nout=int(nout), match=match(ac, K)))
    return pd.DataFrame(rows)


def z_at(res, a0, K0, da=0.02, dl=0.2):
    r = res["both"]
    near = (np.abs(r["ac"][:, None] - a0) < da) & (np.abs(np.log10(r["K"][None, :] / K0)) < dl)
    Z = np.where(near, r["z"], np.nan)
    if not np.isfinite(Z).any():
        return None
    i, k = np.unravel_index(np.nanargmax(Z), Z.shape)
    return dict(ac=round(float(r["ac"][i]), 3), K=round(float(r["K"][k]), 3), z=round(float(Z[i, k]), 2))


summary = {}
NSH = 40
for stage, cat in (("A_all", dark), ("B_nofam", dark[dark.fin.isna()])):
    res = full_scan(cat.a.values, cat.D.values)
    zs, za = shuffle_null(cat.a.values, cat.D.values, NSH)
    thr = float(np.quantile(zs, 0.95))
    t = table(res, zmin=min(thr, 4.0))
    t["above_shuffle95"] = t.z > thr
    t.to_csv(OUT / f"peaks_{stage}.csv", index=False)
    ta = table(res, zmin=3.0, top=5, key="z_anti")
    targ = {r["name"]: z_at(res, r.ac_mem, r.K_mem) for _, r in ref.iterrows()}
    targ[GHOST["name"]] = z_at(res, GHOST["ac"], GHOST["K"])
    print("targeted (best z within 0.02 au and x1.6 in K of each reference V):", targ)
    print(f"\n=== Stage {stage}: N={len(cat)}; real global max z={gmax(res):.2f}; shuffled max z: "
          f"median {np.median(zs):.2f}, 95% {thr:.2f}, max {zs.max():.2f}")
    print(t.to_string(index=False))
    print(f"anti-V: real max {gmax(res, 'z_anti'):.2f}; shuffled 95% {np.quantile(za, 0.95):.2f}")
    print(ta.to_string(index=False))
    summary[stage] = dict(N=len(cat), zmax_real=float(gmax(res)), zmax_shuffle=zs.tolist(),
                          thr95=thr, peaks=t.to_dict("records"), anti_peaks=ta.to_dict("records"),
                          anti_max_real=float(gmax(res, "z_anti")), anti_shuffle=za.tolist(), targeted=targ)
    # figure
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    ax[0].scatter(cat.a, 1 / cat.D, s=1, c="k", alpha=0.4)
    for _, p in t[t.side == "both"].head(5).iterrows():
        aa = np.linspace(-kw["da_max"], kw["da_max"], 200)
        ax[0].plot(p.ac + aa, np.abs(aa) / p.K, lw=1, label=f"a_c={p.ac:.3f} K={p.K:.2f} z={p.z} {p.match}")
    ax[0].set(xlim=(A0, A1), ylim=(0, 1 / Dmin), xlabel="proper a (au)", ylabel="1/D (1/km)",
              title=f"Dark inner belt, stage {stage}, N={len(cat)}")
    ax[0].legend(fontsize=7)
    im = ax[1].pcolormesh(ac_grid, K_grid, res["both"]["z"].T, vmin=0, vmax=max(6, thr + 1), cmap="viridis", shading="auto")
    ax[1].plot(GHOST["ac"], GHOST["K"], "r+", ms=12)
    ax[1].set(yscale="log", xlabel="vertex a_c (au)", ylabel="K (au km)", title=f"V-filter z (both sides); red + = Delbo 2017")
    plt.colorbar(im, ax=ax[1]); plt.tight_layout(); plt.savefig(OUT / f"vscan_{stage}.png", dpi=130); plt.close()

# ---------------- injections into stage B ---------------------------------------------------------
B = dark[dark.fin.isna()]
thrB = summary["B_nofam"]["thr95"]
inj = []
for k in range(12):
    acinj = rng.uniform(2.22, 2.43); n = 60
    ai, Di = vs.inject_family(rng, acinj, GHOST["K"], n, Dmin=5.0, Dmax=40.0, alpha=2.0)
    keep = (ai > A0) & (ai < A1)
    r = vs.scan(np.r_[B.a.values, ai[keep]], np.r_[B.D.values, Di[keep]], ac_grid, K_grid, side="both", **kw)
    near = (np.abs(ac_grid[:, None] - acinj) < 0.02) & (np.abs(np.log10(K_grid[None, :] / GHOST["K"])) < 0.2)
    zbest = np.nanmax(np.where(near, r["z"], np.nan))
    inj.append(dict(ac=round(acinj, 3), n_in_region=int(keep.sum()), z_at_truth=round(float(zbest), 2),
                    recovered=bool(zbest > thrB)))
inj = pd.DataFrame(inj)
print("\nInjections (K=1.7 au km, 60 members 5-40 km) into stage B; threshold = shuffle 95% =", round(thrB, 2))
print(inj.to_string(index=False))
summary["injections"] = inj.to_dict("records")
(OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
print("done")
