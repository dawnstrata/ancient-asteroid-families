"""Figures for the README / write-up.  Output: results/fig_*.png
Palette: validated default categorical order (blue, orange, aqua, yellow), sequential blue ramp,
gray for 'explained'/context marks.  Static figures (no hover layer)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
sys.path.insert(0, str(Path(__file__).parent))
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results"
S1, S2, S3, S4 = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK2, GRID, GRAY = "#191919", "#666666", "#e6e6e6", "#a8a8a8"
BLUES = LinearSegmentedColormap.from_list("b", ["#f4f8fe", "#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0f4a96", "#0e3d7e"])
plt.rcParams.update({"font.size": 9, "axes.edgecolor": GRAY, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "savefig.dpi": 200, "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
RES = {"7:2": 2.256, "10:3": 2.332, "3:1": 2.502, "8:3": 2.705, "5:2": 2.824, "7:3": 2.957, "9:4": 3.030, "2:1": 3.278}


def fig_sensitivity():
    I = pd.read_csv(OUT / "inject_with_baseline.csv")
    I["cls"] = I.job.str.split("_").str[1]; I["region"] = I.job.str.split("_").str[2]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw=dict(width_ratios=[1, 1.15]))
    T = I.pivot_table(index="n_target", columns="age", values="gain", aggfunc="mean")
    for col, N in zip([S1, S2, S3, S4][::-1], T.index):
        ax[0].plot(T.columns, T.loc[N], color=col, lw=2, marker="o", ms=5, mec="white", mew=1)
        ax[0].annotate(f"{N} members", (T.columns[-1], T.loc[N].iloc[-1]), xytext=(6, {15: -5, 30: 5}.get(N, 0)), textcoords="offset points",
                       va="center", color=INK, fontsize=8)
    ax[0].set(xlabel="injected family age (Gyr)", ylabel="excess detection efficiency", xticks=[1, 2, 3, 4],
              xlim=(0.8, 4.9), ylim=(-0.02, 0.65), title="Belt-average sensitivity")
    ax[0].title.set(color=INK, fontsize=10, ha="left", x=0)
    H = I[(I.n_target >= 60) & (I.age >= 3)].pivot_table(index="cls", columns="region", values="gain", aggfunc="mean")
    H = H.reindex(index=["dark", "C", "D", "bright", "S", "X", "V"], columns=["inner", "middle", "pristine", "outer"])
    im = ax[1].imshow(H.clip(lower=0).values, cmap=BLUES, vmin=0, vmax=0.8, aspect="auto")
    for i in range(H.shape[0]):
        for j in range(H.shape[1]):
            v = H.values[i, j]
            ax[1].text(j, i, "–" if np.isnan(v) else f"{v:.2f}", ha="center", va="center", fontsize=8,
                       color="white" if (np.nan_to_num(v) > 0.45) else INK)
    ax[1].set_xticks(range(4), H.columns); ax[1].set_yticks(range(7), H.index); ax[1].grid(False)
    for s in ax[1].spines.values():
        s.set_visible(False)
    ax[1].set_title("Excess efficiency, 3–4 Gyr, ≥ 60 members", color=INK, fontsize=10, loc="left")
    cb = fig.colorbar(im, ax=ax[1], fraction=0.05, pad=0.03); cb.outline.set_visible(False)
    cb.set_label("P(det | injected) − P(det | none)", color=INK2)
    fig.savefig(OUT / "fig_sensitivity.png"); plt.close(fig)


def fig_candidates():
    F = pd.read_csv(OUT / "features_B.csv")
    fig, ax = plt.subplots(figsize=(10, 4))
    for r, a in RES.items():
        ax.axvline(a, color=GRID, lw=1.2, zorder=0); ax.text(a, 9.6, r, ha="center", fontsize=7, color=INK2)
    ax.axhline(4.6, color=GRAY, lw=1, ls="--"); ax.text(3.31, 4.75, "age of Solar System", ha="right", fontsize=7, color=INK2)
    e, u = F[F.explained], F[~F.explained]
    ax.scatter(e.ac, e.age_gyr.clip(upper=9.4), s=12 + 8 * (e.z - 2) ** 2, facecolor="none", edgecolor=GRAY, lw=1,
               label=f"explained ({len(e)}): resonance, edge or age > 4.6 Gyr")
    ax.scatter(u.ac, u.age_gyr.clip(upper=9.4), s=12 + 8 * (u.z - 2) ** 2, color=S1, edgecolor="white", lw=1,
               label=f"unexplained ({len(u)})", zorder=3)
    t = F.loc[(F.ac - 3.117).abs().idxmin()]
    ax.annotate("3.117 au, C/dark", (t.ac, t.age_gyr), xytext=(10, 16), textcoords="offset points", fontsize=8,
                color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.annotate("Delbo 2017\n(not found blind)", (2.366, 4.0), xytext=(2.366, 6.6), ha="center", fontsize=8, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.set(xlabel="V-shape vertex $a_c$ (au)", ylabel="implied age (Gyr)", xlim=(2.14, 3.32), ylim=(0, 10))
    ax.legend(frameon=False, loc="upper left", fontsize=8, bbox_to_anchor=(0, 0.93))
    ax.set_title("Stage-B features (known families removed); marker area ∝ significance", color=INK, fontsize=10, loc="left")
    fig.savefig(OUT / "fig_candidates.png"); plt.close(fig)


def fig_delbo_spin():
    import delbo_spin as DS
    sp = DS.load_spins()
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV", "number"])
    m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
    m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
    m = m.merge(sp, on="number")
    m = m[(np.abs(m.beta) >= 15) & (m.a > 2.15) & (m.a < 2.55) & (m.sini < 0.3) & (m.D > 3) & (m.D <= 50) & (m.kv == 0)]
    d = m[(m.pV < 0.12) & (m.cls != "Sd")]; b = m[m.pV >= 0.12]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
    aa = np.linspace(2.15, 2.55, 400)
    with np.errstate(divide="ignore"):
        ax[0].plot(aa, np.abs(aa - 2.366) / 1.69, color=INK2, lw=1, ls="--")
    ax[0].text(2.16, 0.008, "Delbo V\n($a_c$ 2.366, K 1.69)", fontsize=7, color=INK2, va="bottom")
    for sel, col, lab in [(d.beta < 0, S1, "retrograde"), (d.beta > 0, S2, "prograde")]:
        ax[0].scatter(d.a[sel], 1 / d.D[sel], s=26, color=col, edgecolor="white", lw=0.8, label=f"{lab} ({sel.sum()})", zorder=3)
    ax[0].set(xlabel="proper a (au)", ylabel="1 / D (km$^{-1}$)", xlim=(2.15, 2.55), ylim=(0, 0.25))
    ax[0].legend(frameon=False, fontsize=8, loc="upper right")
    ax[0].set_title("Dark non-family asteroids with spin poles", color=INK, fontsize=10, loc="left")
    edges = [2.15, 2.25, 2.31, 2.366, 2.42, 2.49, 2.55]
    for S, col, lab, off in [(d, S1, "dark", -0.006), (b, GRAY, "bright", 0.006)]:
        x, y, lo, hi = [], [], [], []
        for a0, a1 in zip(edges[:-1], edges[1:]):
            r = (S.beta[(S.a >= a0) & (S.a < a1)] < 0).values
            if len(r) < 3:
                continue
            p = r.mean(); se = np.sqrt(p * (1 - p) / len(r) + 1e-4)
            x.append((a0 + a1) / 2 + off); y.append(p); lo.append(min(p, se)); hi.append(min(1 - p, se))
        ax[1].errorbar(x, y, yerr=[lo, hi], fmt="o", color=col, ms=6, mec="white", mew=1, elinewidth=1.2, capsize=0, label=lab)
    ax[1].axvspan(2.348, 2.372, color=S1, alpha=0.12, lw=0)
    ax[1].text(2.36, 0.04, "spin-only step\n2.356 ± 0.012", ha="center", fontsize=7.5, color=INK)
    for nm, a in [("Polana", 2.42), ("Eulalia", 2.49)]:
        ax[1].axvline(a, color=GRAY, lw=0.8, ls=":"); ax[1].text(a, 1.02, nm, ha="center", fontsize=7, color=INK2)
    ax[1].axhline(0.5, color=GRAY, lw=0.8)
    ax[1].set(xlabel="proper a (au)", ylabel="retrograde fraction", ylim=(0, 1.08), xlim=(2.15, 2.55))
    ax[1].legend(frameon=False, fontsize=8, loc="lower right")
    ax[1].set_title("Spin sense flips at Delbo's vertex (non-family bodies)", color=INK, fontsize=10, loc="left")
    fig.savefig(OUT / "fig_delbo_spin.png"); plt.close(fig)


def fig_recovery():
    T = pd.read_csv(OUT / "recovery_table_A.csv")
    bins = [29, 50, 100, 300, 100000]; labs = ["30–50", "50–100", "100–300", ">300"]
    T["nb"] = pd.cut(T.n_in_sample, bins, labels=labs)
    g = T.groupby("nb", observed=True).recovered.agg(["mean", "count"])
    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.bar(range(len(g)), g["mean"], width=0.6, color=S1, edgecolor="white", lw=2)
    for i, (v, n) in enumerate(zip(g["mean"], g["count"])):
        ax.text(i, v + 0.015, f"{v:.0%}  (n={n})", ha="center", fontsize=8, color=INK)
    ax.axhline(0.10, color=INK2, lw=1, ls="--"); ax.text(3.45, 0.125, "chance", ha="right", fontsize=7.5, color=INK2)
    ax.set_xticks(range(len(g)), g.index); ax.grid(axis="x", visible=False)
    ax.set(xlabel="known-family members in the class sample", ylabel="recovered blind", ylim=(0, 0.6))
    ax.set_title("Stage A: known-family recovery", color=INK, fontsize=10, loc="left")
    fig.savefig(OUT / "fig_recovery_A.png"); plt.close(fig)


def fig_q1():
    T = pd.read_csv(OUT / "q1_primordial.csv"); T = T[(T.ei_source == "bigEI") & (T.cls == "dark")]
    fig, ax = plt.subplots(figsize=(7, 3.9))
    xc = lambda d: np.sqrt(d.D0 * np.minimum(d.D1, 200))
    for rn, col in zip(["middle", "pristine", "outer"], [S2, S3, S4]):
        d = T[T.region == rn]
        ax.plot(xc(d), d.f_prim_UL90.clip(upper=1.05), color=col, lw=2, marker="o", ms=5, mec="white", mew=1,
                label=f"{rn} belt, known families")
    d = T[T.region == "inner"]
    ax.plot(xc(d), d.f_prim_UL90.clip(upper=1.05), color=GRAY, lw=1.5, ls="--", marker="o", ms=4, mec="white",
            label="inner belt, known families")
    ax.plot(xc(d), d.f_prim_UL90_withDelbo.clip(upper=1.05), color=S1, lw=2.4, marker="o", ms=6, mec="white", mew=1,
            label="inner belt, + Delbo 2017 family")
    ax.legend(frameon=False, fontsize=8, loc="center right", bbox_to_anchor=(1.0, 0.42))
    ax.text(5, 1.065, "points at the top: unconstrained", fontsize=7, color=INK2, va="bottom")
    ax.axhline(1.0, color=GRAY, lw=0.8); ax.text(330, 1.0, "born small: all primordial", ha="right", va="bottom", fontsize=7.5, color=INK2)
    ax.set_xscale("log"); ax.set(xlim=(4, 350), ylim=(0, 1.12), xlabel="diameter D (km)",
                                 ylabel="90% upper limit on primordial fraction")
    ax.set_xticks([5, 10, 20, 50, 100, 200], ["5", "10", "20", "50", "100", "200"])
    ax.set_title("Dark asteroids: how many can be non-family (primordial)?", color=INK, fontsize=10, loc="left")
    fig.savefig(OUT / "fig_q1_primordial.png"); plt.close(fig)


def fig_vblur():
    """Ageing model (PLAN 9h) and the C5 verdict against the YORP timescale tau0 (PLAN 9h-9j)."""
    import re
    z = np.load(OUT / "v_blur" / "table.npz"); th, X = z["theta"], np.abs(z["x"])
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw=dict(width_ratios=[1, 1.15]))
    q = np.quantile(X, [0.5, 0.9], axis=1)
    ax[0].fill_between(th, 0, q[1], color=S1, alpha=0.15, lw=0)
    ax[0].plot(th, q[0], color=S1, lw=2, label="median")
    ax[0].plot(th, q[1], color=S1, lw=1, ls="--", label="90th percentile")
    ax[0].axhline(0.785, color=GRAY, lw=0.8, ls=":"); ax[0].text(0.004, 0.80, "sharp injection model (median)", fontsize=7, color=INK2)
    ax[0].set_xscale("log"); ax[0].set(xlim=(th[0], th[-1]), ylim=(0, 1.02), xlabel=r"YORP timescales elapsed, $\theta$ = age / $\tau_Y$",
                                       ylabel=r"|$\Delta a$| / (K/D)")
    ax[0].legend(frameon=False, fontsize=8, loc="lower left")
    ax[0].set_title("(a) How far fragments sit toward the V edge", color=INK, fontsize=10, loc="left")
    def cnt(tag):
        return [int(x) for x in re.findall(r"disfavoured in (\d+)", (OUT / f"c5_mock_belts_{tag}.txt").read_text())]
    a = ax[1]
    a.axvspan(4.91, 18.86, color=S4, alpha=0.18, lw=0); a.axvline(8.0, color=S4, lw=1.5)
    a.text(18.5, 0.2, "measured YORP:\nmedian 8 Myr,\n68% range", fontsize=7, color=INK2, va="bottom", ha="right")
    single = [(2, "phys2_core"), (5, "phys5_core"), (8, "phys8_core"), (15, "phys15"), (50, "phys50_core")]
    perfrag = [(4.8, "yorp10h_core"), (8.0, "yorp6h_core"), (12.0, "yorp4h_core")]
    for k, (pts, col, mk, lab, dx) in enumerate([(single, S1, "o", "one $\\tau_0$ for all fragments", 0.94),
                                                  (perfrag, S2, "s", "$\\tau_0$ drawn per fragment (12 measured)", 1.06)]):
        for j, (t0, tag) in enumerate(pts):
            c = cnt(tag); x = t0 * dx
            a.plot([x, x], [min(c), max(c)], color=col, lw=2, solid_capstyle="round")
            a.plot(x, np.median(c), marker=mk, color=col, ms=6, mec="white", mew=1, ls="none", label=lab if j == 0 else None)
    a.axhline(3, color=GRAY, lw=0.8, ls="--"); a.text(55, 3.15, "3-sample verdict line", fontsize=7, color=INK2, ha="right")
    a.set_xscale("log"); a.set(xlim=(1.5, 70), ylim=(-0.4, 12.5), xlabel=r"YORP timescale $\tau_0$ of a 1-km body at 2.5 au (Myr)",
                               ylabel="samples (of 14) where born big\nis disfavoured")
    a.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"]); a.xaxis.set_minor_formatter(plt.NullFormatter())
    a.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 1.0))
    a.set_title("(b) Born-big test against the YORP timescale (bars: 6 variants)", color=INK, fontsize=10, loc="left")
    fig.savefig(OUT / "fig_vblur.png"); plt.close(fig)


if __name__ == "__main__":
    for f in ([fig_vblur] if "vblur" in sys.argv else (fig_recovery, fig_sensitivity, fig_candidates, fig_delbo_spin, fig_q1, fig_vblur)):
        f(); print("ok", f.__name__)
