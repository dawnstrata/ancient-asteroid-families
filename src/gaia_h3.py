"""Phase 7d (PLAN.md §9f, pre-registered 2026-12-25): Gaia DR4 0.7-um band depth vs spin sense.

H3 predicts no difference in aqueous alteration between prograde and retrograde large dark asteroids.
Primary: dark (pV < 0.10), 2.1 < a < 3.3 au, D >= 100 km, excluding the bodies whose band07 was already seen
(ledger/gaia_h3_seen.txt). Statistic: median band07 prograde - retrograde, p from 20,000 permutations of the spin
labels within the four §9d zones; two-sided Mann-Whitney alongside. Controls: dark D 50-100 km; bright (pV > 0.15)
D >= 50 km. Finding only if primary p < 0.05 with prograde higher and both controls p >= 0.05.
Output: results/gaia_h3.txt
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import spherex_bigbodies as B, delbo_spin as DS

NPERM = 20000


def zone(a):
    for z, lo, hi in B.ZONES:
        if lo <= a < hi:
            return z
    return None


def test(x, rng, label, P):
    pro = x.beta.values > 0; v = x.band07.values; z = x.zone.values
    if pro.sum() < 2 or (~pro).sum() < 2:
        P(f"  {label}: too few (pro {pro.sum()}, retro {(~pro).sum()})"); return np.nan, np.nan
    d0 = np.median(v[pro]) - np.median(v[~pro])
    groups = [np.where(z == g)[0] for g in np.unique(z)]
    null = np.empty(NPERM)
    for i in range(NPERM):
        lab = pro.copy()
        for g in groups:
            lab[g] = rng.permutation(lab[g])
        null[i] = np.median(v[lab]) - np.median(v[~lab])
    p = float((np.sum(np.abs(null) >= abs(d0)) + 1) / (NPERM + 1))
    pmw = stats.mannwhitneyu(v[pro], v[~pro], alternative="two-sided").pvalue
    P(f"  {label}: N = {len(x)} (pro {pro.sum()}, retro {(~pro).sum()}); median band07 pro {np.median(v[pro]):+.4f}, "
      f"retro {np.median(v[~pro]):+.4f}; diff {d0:+.4f}; zone-stratified permutation p = {p:.3g}; Mann-Whitney p = {pmw:.3g}")
    return d0, p


def main():
    out = []
    def P(*s):
        t = " ".join(map(str, s)); print(t); out.append(t)
    rng = np.random.default_rng(2025)
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["number", "a", "D", "pV"])
    m = m[m.number.notna()].copy(); m["number"] = m.number.astype(int)
    b7 = B.band07(); m["band07"] = m.number.map(b7)
    sp = DS.load_spins(); sp = sp[sp.consistent & (np.abs(sp.beta) >= 15)]
    sp = sp.set_index("number").beta if "number" in sp.columns else sp.beta
    m = m[m.band07.notna() & m.number.isin(sp.index) & (m.a > 2.1) & (m.a < 3.3)].copy()
    m["beta"] = sp.loc[m.number].values; m["zone"] = m.a.map(zone)
    seen = {int(l) for l in open(ROOT / "ledger" / "gaia_h3_seen.txt") if l.strip() and not l.startswith("#")}
    dark, bright = m[m.pV < 0.10], m[m.pV > 0.15]
    P("Phase 7d (PLAN §9f): Gaia DR4 0.7-um band depth vs spin sense")
    P("\nPRIMARY: dark, D >= 100 km, excluding bodies already seen")
    d, p = test(dark[(dark.D >= 100) & ~dark.number.isin(seen)], rng, "primary", P)
    P("\nControls")
    _, pc = test(dark[(dark.D >= 50) & (dark.D < 100)], rng, "dark D 50-100 km", P)
    _, pb = test(bright[bright.D >= 50], rng, "bright pV>0.15 D >= 50 km", P)
    finding = (p < 0.05) and (d > 0) and (pc >= 0.05) and (pb >= 0.05)
    P(f"\nVERDICT: {'FINDING - prograde more altered (H3 no-difference prediction rejected)' if finding else 'no finding - H3 no-difference prediction stands'}"
      f" [primary p {p:.3g}, diff {d:+.4f}; control p {pc:.3g}; bright p {pb:.3g}]")
    P("\nSecondary / exploratory (not tested)")
    test(dark[dark.D >= 100], rng, "all dark D >= 100 km (incl. seen)", P)
    test(dark[(dark.D >= 20) & (dark.D < 50)], rng, "dark D 20-50 km", P)
    test(dark[(dark.D >= 10) & (dark.D < 20)], rng, "dark D 10-20 km", P)
    P("  positives band07: " + ", ".join(f"{n}: {b7.get(n, np.nan):.3f}" for n in (51, 13, 19)))
    (ROOT / "results" / "gaia_h3.txt").write_text("\n".join(out) + "\n")




def power(nsim=300, fpro=0.6, fret=0.1, amp=0.03):
    """Sensitivity (added after the verdict, not pre-registered): plant the SPHEREx-hint effect in the primary sample.
    A fraction fpro of prograde and fret of retrograde bodies get +amp in band07 (amp ~ the Ch-type depth of 51/13/19);
    report how often the zone-stratified permutation test (2,000 perms here) gives p < 0.05 with prograde higher."""
    global NPERM
    NPERM = 2000
    rng = np.random.default_rng(11)
    m = pd.read_parquet(ROOT / "data" / "merged.parquet", columns=["number", "a", "D", "pV"])
    m = m[m.number.notna()].copy(); m["number"] = m.number.astype(int)
    b7 = B.band07(); m["band07"] = m.number.map(b7)
    sp = DS.load_spins(); sp = sp[sp.consistent & (np.abs(sp.beta) >= 15)]
    sp = sp.set_index("number").beta if "number" in sp.columns else sp.beta
    m = m[m.band07.notna() & m.number.isin(sp.index) & (m.a > 2.1) & (m.a < 3.3)].copy()
    m["beta"] = sp.loc[m.number].values; m["zone"] = m.a.map(zone)
    seen = {int(l) for l in open(ROOT / "ledger" / "gaia_h3_seen.txt") if l.strip() and not l.startswith("#")}
    x0 = m[(m.pV < 0.10) & (m.D >= 100) & ~m.number.isin(seen)].reset_index(drop=True)
    hits = 0
    for _ in range(nsim):
        x = x0.copy(); pro = x.beta.values > 0
        add = np.where(pro, rng.random(len(x)) < fpro, rng.random(len(x)) < fret) * amp
        x["band07"] = x.band07 + add
        d, p = test(x, rng, "sim", lambda *a: None)
        hits += (p < 0.05) and (d > 0)
    line = f"Sensitivity (post hoc): planted {fpro:.0%} prograde vs {fret:.0%} retrograde with +{amp} -> detected in {hits}/{nsim} = {hits / nsim:.2f}"
    print(line)
    with open(ROOT / "results" / "gaia_h3.txt", "a") as fh:
        fh.write("\n" + line + "\n")


if __name__ == "__main__":
    power() if sys.argv[1:] == ["power"] else main()
