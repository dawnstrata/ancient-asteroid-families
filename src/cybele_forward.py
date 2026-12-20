"""Forward model of resonance-edge spin sorting in the Cybele zone (2:1 at 3.278 to 7:4 at 3.579 au).

PRE-STATED (2026-12-20, before running; motivated by cybele_anomaly.py, where the best 'family' centre
fell exactly on the zone midpoint 3.429):
  Particles start uniform in a over the zone, random spin sense, |cos obliquity| drawn from the observed
  |sin beta| of Cybele spin bodies.  Drift da/dt = s c v(D), v(D) = 5.5e-4 (1.3/rho) / D au/Myr (the
  Nesvorny/Ferrone V-envelope law: 4.5 Gyr at rho 1.3 -> K = 2.49 au km).  Spin sense reverses as a
  Poisson process with mean time tau(D) = tau0 (D / 10 km)^2 (YORP cycles).  Particles leaving the zone
  are removed.  Run time T.
  Grid: rho in {1.0, 1.3, 1.8, 2.5}; tau0 in {0.5, 1, 2, 4, inf} Gyr; T in {2, 3, 4.5} Gyr.
  For each observed body (|beta| >= 15, non-family, sin i < 0.30) with diameter D_i: simulate 3000
  particles with D_i; P_i = retrograde share of survivors within +-0.01 au of a_i (Laplace-smoothed).
  Compare max lnL of this 3-parameter physical model with:
     edge + family (9 params, cybele_anomaly.py): lnL = -77.09;  free edge: -85.81;  constant p: below.
  Verdict rule: if the forward model is within dlnL < 3 of edge + family (it has 6 fewer parameters, so
  AIC favours it), edge sorting explains the anomaly; if it is worse by > 6 (AIC still prefers the family
  model), the anomaly stands.  In between: undecided.
Output: results/cybele_forward.txt
"""
import sys, itertools
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS
import edge_sorting as ES

ROOT = Path(__file__).resolve().parents[1]
ALO, AHI, M, DT = 3.278, 3.579, 3000, 10.0
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s, flush=True); out.append(s)

m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "H", "D", "number"])
m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
z = m[(m.a > ALO) & (m.a < AHI) & (m.sini < 0.30) & (m.kv == 0)].copy()
z["Dz"] = np.where(z.D.notna(), z.D, 1329 / np.sqrt(0.06) * 10 ** (-z.H / 5))
s = z.merge(DS.load_spins(), on="number"); s = s[(np.abs(s.beta) >= 15) & (s.Dz <= 100)]
a_obs, D_obs, r_obs = s.a.values, s.Dz.values, (s.beta.values < 0).astype(float)
cpool = np.abs(np.sin(np.radians(DS.load_spins().merge(z[["number"]], on="number").beta.values)))
k = r_obs.sum(); n = len(r_obs)
P(f"N = {n}; constant-p lnL = {ES.ll(k, n):.2f};  edge+family -77.09; free edge -85.81")


def simulate(D, rho, tau0, T, rng):
    a = rng.uniform(ALO, AHI, M); sgn = rng.choice([-1.0, 1.0], M); c = rng.choice(cpool, M)
    v = 5.5e-4 * (1.3 / rho) / D
    alive = np.ones(M, bool)
    pflip = 0.0 if not np.isfinite(tau0) else 1 - np.exp(-DT / (tau0 * 1e3 * (D / 10) ** 2))
    for _ in range(int(T * 1e3 / DT)):
        a = a + sgn * c * v * DT
        alive &= (a > ALO) & (a < AHI)
        if pflip:
            f = rng.random(M) < pflip; sgn[f] *= -1
    return a[alive], sgn[alive]


best = (-np.inf, None); rows = []
for rho, tau0, T in itertools.product((1.0, 1.3, 1.8, 2.5), (0.5, 1, 2, 4, np.inf), (2, 3, 4.5)):
    rng = np.random.default_rng(7); L = 0.0
    for ai, Di, ri in zip(a_obs, D_obs, r_obs):
        A, S = simulate(Di, rho, tau0, T, rng)
        w = np.abs(A - ai) < 0.01
        p = (np.sum(S[w] < 0) + 1) / (w.sum() + 2)
        L += ri * np.log(p) + (1 - ri) * np.log(1 - p)
    rows.append((rho, tau0, T, L))
    if L > best[0]:
        best = (L, (rho, tau0, T))
    P(f"   rho {rho:3.1f}  tau0 {tau0:>4} Gyr  T {T:3.1f} Gyr   lnL {L:8.2f}")
P(f"\nBEST forward model: rho {best[1][0]}, tau0 {best[1][1]} Gyr, T {best[1][2]} Gyr: lnL = {best[0]:.2f}  "
  f"(edge+family -77.09 -> dlnL = {best[0] + 77.09:+.2f}; AIC difference (family - forward) = {2 * 9 - 2 * (-77.09) - (2 * 3 - 2 * best[0]):+.2f})")
# predicted retrograde-share profile at the best parameters for D = 10, 20, 40 km
rng = np.random.default_rng(8)
for Dp in (10, 20, 40):
    A, S = simulate(Dp, *best[1], rng)
    prof = [f"{x:.2f}:{np.mean(S[(A >= x) & (A < x + 0.03)] < 0):.2f}" if ((A >= x) & (A < x + 0.03)).sum() > 20 else f"{x:.2f}:--"
            for x in np.arange(3.28, 3.56, 0.03)]
    P(f"   predicted retro share, D = {Dp} km: " + "  ".join(prof))
pd.DataFrame(rows, columns=["rho", "tau0", "T", "lnL"]).to_csv(ROOT / "results" / "cybele_forward.csv", index=False)
(ROOT / "results" / "cybele_forward.txt").write_text("\n".join(out) + "\n")
