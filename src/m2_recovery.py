"""M2: blind recovery of the two published ancient inner-belt families with filter v2.

  * Delbo et al. 2017 dark primordial family: a_c ~ 2.366 au, K_F ~ 0.59 km^-1 au^-1 -> K ~ 1.69 au km
  * Ferrone et al. 2023 S-type ancient family:  a_c = 2.369 au, K_F = 0.73 -> K ~ 1.37 au km
Filter v2: Bolin/Delbo/Ferrone a_w lobes (fixed offset in a), known families removed by V envelope
(src/families.py), significance from size-permutation (C1) AND local jittered-rank size-permutation (C3, width 0.04 au) nulls,
peak prominence to reject ridges. The scan is run blind over the full (a_c, K) grid; the targets are
only looked up afterwards.
Usage: .venv/bin/python src/m2_recovery.py [n_null]
"""
import json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import vshape as vs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "m2"; OUT.mkdir(parents=True, exist_ok=True)
NNULL = int(sys.argv[1]) if len(sys.argv) > 1 else 40
rng = np.random.default_rng(42)

m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "e", "sini", "H", "D", "pV", "fin"])
kv = pd.read_parquet(ROOT / "data" / "known_v.parquet")
m["kv_fin"] = kv.kv_fin.values
A0, A1 = 2.10, 2.50
base = m[(m.a > A0) & (m.a < A1) & (m.sini < 0.30) & m.D.notna() & m.pV.notna() & (m.D >= 2) & (m.D <= 100)]
PV_SPLIT = 0.12328   # Ferrone 2023 double-Gaussian split (Delbo 2017 used 0.12)
samples = {
    "dark": (base.pV < PV_SPLIT, dict(name="Delbo2017", ac=2.366, K=1 / 0.59)),
    "bright": (base.pV >= PV_SPLIT, dict(name="Ferrone2023", ac=2.369, K=1 / 0.73)),
}
ac_grid = np.arange(A0 + 0.01, A1 - 0.0099, 0.002)
K_grid = np.logspace(np.log10(0.3), np.log10(5.0), 50)
AWS = (0.021, 0.03, 0.04, 0.056)
DAMAX = 0.40
SIDES = ("both", "left", "right")


def scan_all(a, D, aw):
    return {s: vs.scan(a, D, ac_grid, K_grid, side=s, mode="aw", aw=aw, da_max=DAMAX, nmin=15) for s in SIDES}


def gmax(r):
    return max(np.nanmax(r[s]["z"]) if np.isfinite(r[s]["z"]).any() else -np.inf for s in SIDES)


def near(r, ac, K, da=0.02, dl=0.12):
    """Best z (any side) within 0.02 au and x1.3 in K of a target."""
    best = None
    for s in SIDES:
        Z = r[s]["z"]
        msk = (np.abs(ac_grid[:, None] - ac) < da) & (np.abs(np.log10(K_grid[None, :] / K)) < dl)
        Zm = np.where(msk, Z, np.nan)
        if not np.isfinite(Zm).any():
            continue
        i, k = np.unravel_index(np.nanargmax(Zm), Zm.shape)
        if best is None or Zm[i, k] > best["z"]:
            best = dict(side=s, ac=round(float(ac_grid[i]), 3), K=round(float(K_grid[k]), 3),
                        z=round(float(Zm[i, k]), 2), Nin=int(r[s]["Nin"][i, k]), Nout=int(r[s]["Nout"][i, k]),
                        prom=round(vs.prominence(r[s], i, k), 2))
    return best


report = {}
t0 = time.time()
for cls, (sel, tgt) in samples.items():
    cat = base[sel & (base.kv_fin == 0)]
    report[cls] = dict(N=len(cat), N_before_removal=int(sel.sum()), target=tgt, aw={})
    print(f"\n##### {cls}: {sel.sum()} objects, {len(cat)} after V-envelope family removal; target {tgt}")
    for aw in AWS:
        r = scan_all(cat.a.values, cat.D.values, aw)
        g1 = [gmax(scan_all(cat.a.values, vs.shuffle_sizes(cat.D.values, rng), aw)) for _ in range(NNULL)]
        g3 = [gmax(scan_all(cat.a.values, vs.shuffle_sizes_jitter(cat.a.values, cat.D.values, rng, 0.04), aw))
              for _ in range(NNULL)]
        t95_1, t95_3 = float(np.quantile(g1, 0.95)), float(np.quantile(g3, 0.95))
        hit = near(r, tgt["ac"], tgt["K"])
        pk = []
        for s in SIDES:
            for ac, K, z, nin, nout in vs.peaks(r[s], zmin=t95_1, top=6, min_sep_a=0.02, min_sep_logK=0.12):
                i = int(np.argmin(np.abs(ac_grid - ac))); k = int(np.argmin(np.abs(K_grid - K)))
                pk.append(dict(side=s, ac=round(ac, 3), K=round(K, 3), z=round(z, 2), Nin=int(nin), Nout=int(nout),
                               prom=round(vs.prominence(r[s], i, k), 2),
                               age_gyr=round(vs.age_gyr(K, 0.06 if cls == "dark" else 0.22, ac,
                                                         1.5 if cls == "dark" else 2.6), 2)))
        pk = sorted(pk, key=lambda d: -d["z"])
        # empirical p-value of the target z against each null's global max
        p1 = float(np.mean(np.array(g1) >= (hit["z"] if hit else np.inf)))
        p3 = float(np.mean(np.array(g3) >= (hit["z"] if hit else np.inf)))
        print(f"  a_w={aw}: real max z {gmax(r):.2f} | C1 shuffle 95% {t95_1:.2f} | C3 local 95% {t95_3:.2f} | "
              f"target -> {hit} | global p(C1)={p1:.3f} p(C3)={p3:.3f}  [{time.time()-t0:.0f}s]")
        for d in pk[:6]:
            print("     ", d)
        report[cls]["aw"][str(aw)] = dict(zmax=float(gmax(r)), null_C1=g1, null_C3=g3, t95_C1=t95_1, t95_C3=t95_3,
                                          target=hit, p_C1=p1, p_C3=p3, peaks=pk)
        if aw == 0.03:
            fig, ax = plt.subplots(1, 2, figsize=(13, 5))
            ax[0].scatter(cat.a, 1 / cat.D, s=1, c="k", alpha=0.4)
            aa = np.linspace(-DAMAX, DAMAX, 200)
            ax[0].plot(tgt["ac"] + aa, np.abs(aa) / tgt["K"], "r-", lw=1, label=tgt["name"] + " (published)")
            if hit:
                ax[0].plot(hit["ac"] + aa, np.abs(aa) / hit["K"], "b--", lw=1, label=f"best near target z={hit['z']}")
            ax[0].set(xlim=(A0, A1), ylim=(0, 0.5), xlabel="proper a (au)", ylabel="1/D (1/km)",
                      title=f"{cls}, known-family V's removed, N={len(cat)}"); ax[0].legend(fontsize=8)
            im = ax[1].pcolormesh(ac_grid, K_grid, r["both"]["z"].T, vmin=0, vmax=max(5, t95_3 + 1), shading="auto")
            ax[1].plot(tgt["ac"], tgt["K"], "r+", ms=14)
            ax[1].set(yscale="log", xlabel="a_c (au)", ylabel="K (au km)", title=f"z (both sides), a_w={aw}")
            plt.colorbar(im, ax=ax[1]); plt.tight_layout(); plt.savefig(OUT / f"m2_{cls}_aw0.03.png", dpi=130); plt.close()
    (OUT / "m2_recovery.json").write_text(json.dumps(report, indent=1, default=float))
print("done")
