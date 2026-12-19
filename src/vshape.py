"""Yarkovsky V-shape matched filter.

A family with vertex a_c and envelope K (au km) occupies |a - a_c| <= K / D.  With
u = |a - a_c| * D, members have u <= K and the V border is a sharp drop of the u-density at u = K.

For each trial (a_c, K, w, side) we count
    N_in  = #{K(1-w) < u <= K},      N_out = #{K < u <= K(1+w)}
inside an a-window |a - a_c| <= da_max (one side or both), and compare the border contrast with its
expectation under the size-permutation null (D shuffled among the objects in the window; a and D
independent).  The null expectation is computed exactly (no Monte Carlo):
    B(lo, hi) = sum_i [F(hi/|da_i|) - F(lo/|da_i|)],  F = empirical CDF (counts/N) of D in the window.
Statistic: conditional on n = N_in + N_out, under the null N_in ~ Binomial(n, p0), p0 = B_in/(B_in+B_out).
z = Gaussian-equivalent of the exact upper-tail probability P(X >= N_in).  Requires n >= nmin.
Global significance is calibrated empirically by re-running the whole scan on size-shuffled
catalogues (look-elsewhere effect included), not by the nominal z.

Conversion to Nesvorny's C (|a-a_c| = C 10^{0.2H}):  K = C * 1329 / sqrt(pV).
"""
import numpy as np
from scipy import stats


def C_to_K(C, pV):
    return C * 1329.0 / np.sqrt(pV)


def K_to_C(K, pV):
    return K * np.sqrt(pV) / 1329.0


def scan(a, Dkm, ac_grid, K_grid, w=0.25, da_max=0.25, side="both", Dmin=None, Dmax=None, nmin=15):
    """Return dict of arrays shaped (len(ac_grid), len(K_grid)): z, Nin, Nout, lam."""
    a = np.asarray(a, float)
    Dkm = np.asarray(Dkm, float)
    m = np.isfinite(a) & np.isfinite(Dkm) & (Dkm > 0)
    if Dmin is not None:
        m &= Dkm >= Dmin
    if Dmax is not None:
        m &= Dkm <= Dmax
    a, Dkm = a[m], Dkm[m]
    K = np.asarray(K_grid, float)
    nA, nK = len(ac_grid), len(K)
    Z = np.full((nA, nK), np.nan); ZA = np.full((nA, nK), np.nan); Nin = np.zeros((nA, nK)); Nout = np.zeros((nA, nK)); Lam = np.full((nA, nK), np.nan)
    edges_hi = K * (1 + w); edges_lo = K * (1 - w)
    for j, ac in enumerate(ac_grid):
        d = a - ac
        if side == "left":
            sel = (d < 0) & (d >= -da_max)
        elif side == "right":
            sel = (d > 0) & (d <= da_max)
        else:
            sel = (np.abs(d) <= da_max) & (d != 0)
        if sel.sum() < 20:
            continue
        ad = np.abs(d[sel]); Dw = np.sort(Dkm[sel]); n = len(Dw)
        u = np.sort(ad * Dkm[sel])
        c = lambda x: np.searchsorted(u, x, side="right")
        nin = c(K) - c(edges_lo); nout = c(edges_hi) - c(K)
        # exact permutation-null expectation, binned in |da| for speed
        hb = np.histogram(ad, bins=400, range=(0, da_max))
        cnt, be = hb; mid = 0.5 * (be[1:] + be[:-1]); keep = cnt > 0
        cnt, mid = cnt[keep], mid[keep]
        F = lambda x: np.searchsorted(Dw, x, side="right") / n
        def B(lo, hi):
            return (cnt[:, None] * (F(hi[None, :] / mid[:, None]) - F(lo[None, :] / mid[:, None]))).sum(0)
        bin_ = B(edges_lo, K); bout = B(K, edges_hi)
        ntot = nin + nout
        with np.errstate(divide="ignore", invalid="ignore"):
            p0 = bin_ / (bin_ + bout)
        ok = (ntot >= nmin) & (bin_ > 0.5) & (bout > 0.5) & np.isfinite(p0)
        if ok.any():
            pt = stats.binom.sf(nin[ok] - 1, ntot[ok], p0[ok])          # P(X >= N_in)
            Z[j, ok] = stats.norm.isf(np.clip(pt, 1e-300, 1.0))
            pa = stats.binom.cdf(nin[ok], ntot[ok], p0[ok])              # anti-V: P(X <= N_in)
            ZA[j, ok] = stats.norm.isf(np.clip(pa, 1e-300, 1.0))
        Nin[j] = nin; Nout[j] = nout; Lam[j] = ntot * p0
    return dict(z=Z, z_anti=ZA, Nin=Nin, Nout=Nout, lam=Lam, ac=np.asarray(ac_grid), K=K)


def peaks(res, zmin=4.0, min_sep_a=0.02, min_sep_logK=0.15, top=20, key="z"):
    """Greedy non-maximum suppression over the (a_c, log K) plane."""
    Z = np.nan_to_num(res[key], nan=-np.inf)
    out = []
    idx = np.dstack(np.unravel_index(np.argsort(Z, axis=None)[::-1], Z.shape))[0]
    for i, k in idx:
        if Z[i, k] < zmin or len(out) >= top:
            break
        ac, K = res["ac"][i], res["K"][k]
        if any(abs(ac - p[0]) < min_sep_a and abs(np.log10(K / p[1])) < min_sep_logK for p in out):
            continue
        out.append((ac, K, Z[i, k], res["Nin"][i, k], res["Nout"][i, k]))
    return out


def shuffle_sizes(Dkm, rng):
    return rng.permutation(np.asarray(Dkm))


def inject_family(rng, ac, K, n, Dmin, Dmax, alpha=2.5, conc=0.35, side="both"):
    """Synthetic family: cumulative SFD N(>D) ~ D^-alpha between Dmin and Dmax; each member placed at
    |a-a_c| = (K/D) x with x = U^conc (conc<1 piles members toward the border, as in an evolved
    Yarkovsky family where obliquities have been driven to 0/180 deg).  Returns (a, D)."""
    u = rng.random(n)
    Dm = (Dmin ** -alpha - u * (Dmin ** -alpha - Dmax ** -alpha)) ** (-1 / alpha)
    x = rng.uniform(0, 1, n) ** conc
    sgn = rng.choice([-1, 1], n) if side == "both" else (np.ones(n) if side == "right" else -np.ones(n))
    a = ac + sgn * K / Dm * x
    return a, Dm
