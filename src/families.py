"""Known-family removal by V envelope (Delbo 2017 / Ferrone 2023 style), for all 1.25 M objects.

HCM membership lists are conservative: feasibility re-detected the Nysa-Polana halo after removing
catalogued members. For each census family (Nesvorny 2026) we therefore:
  1. find the vertex a_c minimising the 95th percentile of C_i = |a_i - a_c| 10^(-0.2 H_i) over members;
  2. set the envelope C_env = max(C0_catalogue, that 95th percentile) * (1 + margin);
  3. flag every object (member or not) with |a - a_c| 10^(-0.2 H) <= C_env AND whose (e, sin i) lies
     within `nsig` robust sigmas of the members' (e, sin i) cloud.
H is from the proper-element catalogue, so this works without diameters.
Output: data/known_v.parquet with columns idx (row in merged.parquet), kv_fin (first matching family,
largest first), kv_n (number of family envelopes containing the object).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from catalog import family_table, load_families

ROOT = Path(__file__).resolve().parents[1]


def fit_vertex(a, H, grid_step=0.0005, q=0.95):
    x = 10 ** (-0.2 * H)
    lo, hi = np.quantile(a, [0.02, 0.98])
    g = np.arange(lo, hi + grid_step, grid_step)
    qs = np.array([np.quantile(np.abs(a - ac) * x, q) for ac in g])
    k = int(np.argmin(qs))
    return g[k], qs[k]


def envelopes(m, margin=0.15, nsig=3.0, min_members=20):
    """m must carry 'desig'. Uses full (overlapping) membership lists, not the de-duplicated 'fin'."""
    ft = family_table().set_index("fin")
    mem = load_families(unique=False).merge(m[["desig", "a", "e", "sini", "H"]], on="desig", how="inner")
    fams = mem.groupby("fin")
    rows = []
    for fin, g in fams:
        if len(g) < min_members:
            continue
        ac, c95 = fit_vertex(g.a.values, g.H.values)
        C0 = ft.loc[int(fin), "C0"] * 1e-4 if int(fin) in ft.index and ft.loc[int(fin), "C0"] > 0 else np.nan
        Cenv = np.nanmax([c95, C0]) * (1 + margin)
        med = g[["e", "sini"]].median().values
        sig = 1.4826 * (g[["e", "sini"]] - med).abs().median().values
        sig = np.maximum(sig, [0.002, 0.002])
        rows.append(dict(fin=int(fin), name=ft.loc[int(fin), "name"] if int(fin) in ft.index else "?",
                         n=len(g), ac=ac, C95=c95, C0=C0, Cenv=Cenv, e0=med[0], s0=med[1],
                         se=sig[0], ss=sig[1], amin=g.a.min(), amax=g.a.max(), nsig=nsig))
    return pd.DataFrame(rows).sort_values("n", ascending=False)


def flag(m, env):
    a = m.a.values; x = 10 ** (-0.2 * m.H.values); e = m.e.values; s = m.sini.values
    kv_fin = np.zeros(len(m), dtype=np.int32); kv_n = np.zeros(len(m), dtype=np.int16)
    for r in env.itertuples():
        inV = np.abs(a - r.ac) * x <= r.Cenv
        inEI = ((e - r.e0) / r.se) ** 2 + ((s - r.s0) / r.ss) ** 2 <= r.nsig ** 2
        hit = inV & inEI
        kv_fin[hit & (kv_fin == 0)] = r.fin
        kv_n[hit] += 1
    return kv_fin, kv_n


if __name__ == "__main__":
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["desig", "a", "e", "sini", "H", "fin"])
    env = envelopes(m)
    env.to_csv(ROOT / "results" / "known_family_envelopes.csv", index=False)
    kv_fin, kv_n = flag(m, env)
    out = pd.DataFrame(dict(idx=np.arange(len(m)), kv_fin=kv_fin, kv_n=kv_n))
    out.to_parquet(ROOT / "data" / "known_v.parquet")
    inb = (m.a > 2.1) & (m.a < 3.3)
    print(f"{len(env)} family envelopes; flagged {np.mean(kv_fin[inb] > 0):.1%} of main-belt objects "
          f"(catalogued members: {m.fin[inb].notna().mean():.1%})")
    print(env.head(15)[["fin", "name", "n", "ac", "C95", "C0", "Cenv"]].to_string(index=False))
