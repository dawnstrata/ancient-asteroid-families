"""Blind spin-step search with a resonance-edge-sorting null (rerun of src/spin_scan.py stage B).

Motivation: resonances sort spin senses (Hanus et al. 2011).  In a resonance-bounded zone this alone
makes a retrograde->prograde gradient, and near-saturated sorting a step near the zone midpoint (N-body,
src/cybele_nbody.py).  The original scan's null (spin-sign permutation) ignores this, so its steps,
including Delbo's, may partly be edge sorting.

PRE-REGISTERED (2026-12-21, before running):
  Bodies: combined spins (Durech + Gaia DR4), |beta| >= 15, non-family (kv == 0), sin i < 0.30,
    WISE D <= 100 km; dark (pV < 0.12, not Sd) and bright (pV >= 0.12) separately.
  Edge sets:
    MAJOR: nu6 2.100 | 3:1 2.502 | 5:2 2.824 | 7:3 2.957 | 2:1 3.278               (4 zones)
    ALL  : MAJOR + 7:2 2.256, 10:3 2.332, 8:3 2.705, 9:4 3.030, 11:5 3.075          (9 zones)
  Per zone x class (>= 40 bodies):
    E  = free edge model (src/edge_sorting.py): layers (a - a_lo) D <= K_lo, (a_hi - a) D <= K_hi,
         K on 16 log steps 0.15-8 au km, retrograde fractions free per zone.
    EF = E + one family step at a_c (grid 0.004 au, >= 0.015 au from the edges) with K_f on 10 log
         steps 0.15-8; p_in > p_out required.
    Profile dlnL(a_c) = max lnL(EF | a_c) - max lnL(E).  Peaks: local maxima >= 0.03 au apart.
    Null: 100 parametric-bootstrap replicas from the best-fit E; global p of a peak = fraction of
    replica profile maxima >= its dlnL.
  Attribution (src/spin_attrib.label, family spin vertices from the combined-catalogue run, class
    match, family sin i centre < 0.33): halo > resonance > edge > UNATTRIBUTED; chance rates from
    2000 random a_c per zone; excess of UNATTRIBUTED tested with Poisson.
  Delbo verdict: SURVIVES if the INNER dark zone containing 2.366 has a peak within +-0.02 au of 2.366
    with p < 0.05 in BOTH edge sets; WEAKENED if only in one; FAILS if in neither.
Output: results/spin_scan_edge/<set>.csv (peaks), results/spin_scan_edge.txt
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
import delbo_spin as DS, spin_attrib as SA

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "spin_scan_edge"; OUT.mkdir(parents=True, exist_ok=True)
KE = np.logspace(np.log10(0.15), np.log10(8.0), 16)
KF = np.logspace(np.log10(0.15), np.log10(8.0), 10)
MAJOR = [2.100, 2.502, 2.824, 2.957, 3.278]
ALL = sorted(MAJOR + [2.256, 2.332, 2.705, 3.030, 3.075])
NB = 100
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s, flush=True); out.append(s)


def ll(k, n):
    p = np.clip(np.where(n > 0, k / np.maximum(n, 1), 0.5), 1e-9, 1 - 1e-9)
    return np.where(n > 0, k * np.log(p) + (n - k) * np.log(1 - p), 0.0)


class Zone:
    def __init__(self, a, D, alo, ahi):
        dlo, dhi = (a - alo) * D, (ahi - a) * D
        Z = []
        for Kl in KE:
            for Kh in KE:
                inl, inh = dlo <= Kl, dhi <= Kh
                z = np.full(len(a), 2); z[inl] = 0; z[inh] = 1; z[inl & inh & (dlo / Kl <= dhi / Kh)] = 0
                Z.append(z)
        Z = np.array(Z)
        self.E = [(Z == j).astype(float) for j in range(3)]                  # 3 x (C, N)
        self.acs = np.arange(alo + 0.015, ahi - 0.0149, 0.004)
        lo, hi = [], []
        for ac in self.acs:
            for K in KF:
                inV = np.abs(a - ac) * D <= K; lo.append(inV & (a < ac)); hi.append(inV & (a > ac))
        self.lo = np.array(lo, float); self.hi = np.array(hi, float)          # (F, N)
        self.rest = 1 - self.lo - self.hi
        self.nl, self.nh = self.lo.sum(1), self.hi.sum(1)
        self.Nr = [E @ self.rest.T for E in self.E]                          # 3 x (C, F)
        self.Ne = [E.sum(1) for E in self.E]

    def profile(self, r):
        LE = np.max(sum(ll(E @ r, n) for E, n in zip(self.E, self.Ne)))
        kl, kh = self.lo @ r, self.hi @ r
        ok = (self.nl >= 5) & (self.nh >= 5) & (kl / np.maximum(self.nl, 1) > kh / np.maximum(self.nh, 1))
        Lf = ll(kl, self.nl) + ll(kh, self.nh)                               # (F,)
        rr = self.rest * r
        Lrest = sum(ll(E @ rr.T, Nr) for E, Nr in zip(self.E, self.Nr))     # (C, F)
        L = np.where(ok, Lf + Lrest.max(0), -np.inf)
        return L.reshape(len(self.acs), len(KF)).max(1) - LE                # dlnL per a_c

    def best_E(self, r):
        L = sum(ll(E @ r, n) for E, n in zip(self.E, self.Ne)); c = int(np.argmax(L))
        p = np.array([(E[c] @ r) / max(E[c].sum(), 1) for E in self.E])
        return np.sum([E[c] * p[j] for j, E in enumerate(self.E)], 0)        # per-body retro prob


def peaks(acs, prof, sep=0.03):
    out_ = []
    for i in np.argsort(prof)[::-1]:
        if not np.isfinite(prof[i]) or prof[i] <= 0:
            break
        if all(abs(acs[i] - acs[j]) >= sep for j in out_):
            out_.append(i)
    return out_


if __name__ == "__main__":
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["a", "sini", "D", "pV", "number"])
    m["cls"] = pd.read_parquet(ROOT / "data" / "classes.parquet").cls.values
    m["kv"] = pd.read_parquet(ROOT / "data" / "known_v.parquet").kv_fin.values
    m = m.merge(DS.load_spins(), on="number")
    m = m[(np.abs(m.beta) >= 15) & (m.kv == 0) & (m.sini < 0.30) & m.D.notna() & m.pV.notna() & (m.D <= 100)]
    F = SA.family_vertices()
    from catalog import family_table
    pv = family_table().set_index("fin").pV
    F["fam_cls"] = [("any" if pv.get(f, -1) <= 0 else ("dark" if pv.get(f) < 0.12 else "bright")) for f in F.fin]
    rng = np.random.default_rng(21)
    verdict = {}
    for set_name, edges in [("MAJOR", MAJOR), ("ALL", ALL)]:
        rows, chance = [], []
        P(f"\n===== edge set {set_name}: {edges}")
        for alo, ahi in zip(edges[:-1], edges[1:]):
            for cls in ("dark", "bright"):
                s = m[(m.a > alo) & (m.a < ahi)]
                s = s[(s.pV < 0.12) & (s.cls != "Sd")] if cls == "dark" else s[s.pV >= 0.12]
                if len(s) < 40:
                    P(f"   {alo:.3f}-{ahi:.3f} {cls:6s} N={len(s):4d}: too few"); continue
                a, D, r = s.a.values, s.D.values, (s.beta.values < 0).astype(float)
                Zn = Zone(a, D, alo, ahi); prof = Zn.profile(r); pr = Zn.best_E(r)
                null = np.array([np.max(Zn.profile((rng.random(len(a)) < pr).astype(float))) for _ in range(NB)])
                pk = peaks(Zn.acs, prof); n_sig = 0
                for i in pk:
                    p = float(np.mean(null >= prof[i]))
                    if p >= 0.05:
                        continue
                    n_sig += 1
                    lab = SA.label(Zn.acs[i], 0.0, 0.30, alo, ahi, F, cls)
                    rows.append(dict(set=set_name, zone=f"{alo:.3f}-{ahi:.3f}", cls=cls, N=len(s), ac=round(float(Zn.acs[i]), 3),
                                     dlnL=round(float(prof[i]), 2), p=p, label=lab))
                L = pd.Series([SA.label(x, 0.0, 0.30, alo, ahi, F, cls).split(":")[0] for x in rng.uniform(alo + 0.015, ahi - 0.015, 2000)])
                chance.append(dict(zone=f"{alo:.3f}-{ahi:.3f}", cls=cls, **L.value_counts(normalize=True).to_dict()))
                dl = prof[np.argmin(np.abs(Zn.acs - 2.366))] if alo < 2.366 < ahi else np.nan
                P(f"   {alo:.3f}-{ahi:.3f} {cls:6s} N={len(s):4d}: {n_sig} steps p<0.05 (null 95% {np.quantile(null, .95):.2f})"
                  + (f"; dlnL at 2.366 = {dl:.2f}" if np.isfinite(dl) else ""))
        T = pd.DataFrame(rows); C = pd.DataFrame(chance).fillna(0)
        T.to_csv(OUT / f"{set_name}.csv", index=False)
        if len(T):
            T["kind"] = T.label.str.split(":").str[0]
            P(T[["zone", "cls", "N", "ac", "dlnL", "p", "label"]].to_string(index=False))
            for kind in ("UNATTRIBUTED", "halo"):
                exp = float(sum(C[(C.zone == z) & (C.cls == c)][kind].sum() if kind in C else 0 for z, c in zip(T.zone, T.cls)))
                obs = int((T.kind == kind).sum())
                P(f"   {kind:13s} observed {obs:3d}  expected by chance {exp:5.1f}  P(>=obs) {stats.poisson.sf(obs - 1, exp):.3g}")
            d = T[(T.cls == "dark") & (np.abs(T.ac - 2.366) <= 0.02)]
            verdict[set_name] = len(d) > 0
            P(f"   Delbo (dark peak within 0.02 au of 2.366, p<0.05): {'YES' if len(d) else 'NO'}"
              + (f" at {d.ac.iloc[0]} (dlnL {d.dlnL.iloc[0]}, p {d.p.iloc[0]:.2f})" if len(d) else ""))
        else:
            verdict[set_name] = False
    v = sum(verdict.values())
    P(f"\nDELBO VERDICT: {'SURVIVES' if v == 2 else ('WEAKENED' if v == 1 else 'FAILS')} ({verdict})")
    (ROOT / "results" / "spin_scan_edge.txt").write_text("\n".join(out) + "\n")
