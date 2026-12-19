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

Delbo 2017 / Ferrone 2023 write 1/D = K_F |a - a_c| (K_F in km^-1 au^-1): K = 1/K_F.\nAge (Ferrone 2023 eq. 3, from Nesvorny 2015): t ~ 1 Gyr (C/1e-4 au) (a_c/2.5 au)^2 (rho/2.5 g cm^-3).\nConversion to Nesvorny's C (|a-a_c| = C 10^{0.2H}):  K = C * 1329 / sqrt(pV).
"""
import numpy as np
from scipy import stats


def C_to_K(C, pV):
    return C * 1329.0 / np.sqrt(pV)


def K_to_C(K, pV):
    return K * np.sqrt(pV) / 1329.0


def age_gyr(K, pV, ac, rho=2.5):
    """Ferrone et al. 2023 eq. 3 (after Nesvorny et al. 2015), in our K convention (au km)."""
    return (K_to_C(K, pV) / 1e-4) * (ac / 2.5) ** 2 * (rho / 2.5)


def _bounds(ad, K, mode, w, aw, void=False):
    """Per-object D-intervals (lo_in, mid, hi_out) for the interior band (lo_in, mid] and exterior band
    (mid, hi_out], broadcast over ad (n,1) x K (1,nK).
    mode 'frac': bands in u = |da| D of fractional width w  (u in (K(1-w), K] and (K, K(1+w)]).
    mode 'aw'  : Bolin/Delbo/Ferrone lobes offset by a_w in semimajor axis at fixed D
                 (|da| in (K/D - aw, K/D] and (K/D, K/D + aw])."""
    mid = K / ad
    if mode == "frac":
        return K * (1 - w) / ad, mid, K * (1 + w) / ad
    lo = K / (ad + aw)
    if void:   # exterior = the whole region beyond the border (Delbo 2017 "void"), D in (K/|da|, inf)
        return lo, mid, np.full(np.broadcast(ad, K).shape, np.inf)
    with np.errstate(divide="ignore"):
        hi = np.where(ad > aw, K / np.maximum(ad - aw, 1e-12), np.inf)
    return lo, mid, hi


def scan(a, Dkm, ac_grid, K_grid, w=0.25, da_max=0.25, side="both", Dmin=None, Dmax=None, nmin=15,
         mode="frac", aw=0.03, nbins=400, void=False):
    """Return dict of arrays shaped (len(ac_grid), len(K_grid)): z, z_anti, Nin, Nout, lam."""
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
    Z = np.full((nA, nK), np.nan); ZA = np.full((nA, nK), np.nan); ZV = np.full((nA, nK), np.nan); BO = np.full((nA, nK), np.nan)
    Nin = np.zeros((nA, nK)); Nout = np.zeros((nA, nK)); Lam = np.full((nA, nK), np.nan)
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
        ad = np.abs(d[sel]); Ds = Dkm[sel]; Dw = np.sort(Ds); n = len(Dw)
        # observed counts (exact, per object)
        lo, mid, hi = _bounds(ad[:, None], K[None, :], mode, w, aw, void)
        Dc = Ds[:, None]
        nin = ((Dc > lo) & (Dc <= mid)).sum(0)
        nout = ((Dc > mid) & (Dc <= hi)).sum(0)
        # exact permutation-null expectation, binned in |da|
        cnt, be = np.histogram(ad, bins=nbins, range=(0, da_max))
        xm = 0.5 * (be[1:] + be[:-1]); keep = cnt > 0
        cnt, xm = cnt[keep], xm[keep]
        F = lambda x: np.searchsorted(Dw, x, side="right") / n
        lo, mid, hi = _bounds(xm[:, None], K[None, :], mode, w, aw, void)
        bin_ = (cnt[:, None] * (F(mid) - F(lo))).sum(0)
        bout = (cnt[:, None] * (F(np.where(np.isfinite(hi), hi, 1e30)) - F(mid))).sum(0)
        ntot = nin + nout
        with np.errstate(divide="ignore", invalid="ignore"):
            p0 = bin_ / (bin_ + bout)
        ok = (ntot >= nmin) & (bin_ > 0.5) & (bout > 0.5) & np.isfinite(p0)
        if ok.any():
            pt = stats.binom.sf(nin[ok] - 1, ntot[ok], p0[ok])          # P(X >= N_in)
            Z[j, ok] = stats.norm.isf(np.clip(pt, 1e-300, 1.0))
            pa = stats.binom.cdf(nin[ok], ntot[ok], p0[ok])              # anti-V: P(X <= N_in)
            ZA[j, ok] = stats.norm.isf(np.clip(pa, 1e-300, 1.0))
        if void:  # unconditional deficit beyond the border vs the permutation expectation (Poisson)
            okv = (bout >= 2.0) & (nin >= 5)
            ZV[j, okv] = stats.norm.isf(np.clip(stats.poisson.cdf(nout[okv], bout[okv]), 1e-300, 1.0))
            BO[j] = bout
        Nin[j] = nin; Nout[j] = nout; Lam[j] = ntot * p0
    return dict(z=Z, z_anti=ZA, z_void=ZV, B_out=BO, Nin=Nin, Nout=Nout, lam=Lam, ac=np.asarray(ac_grid), K=K)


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


def shuffle_sizes_local(a, Dkm, rng, width=0.04):
    """Structured null: permute D only among objects within a-bins of the given width (random bin
    phase).  Keeps large-scale a-D gradients (resonance/edge depletion, halo trends) but destroys
    borders sharper than the bin."""
    a = np.asarray(a); D = np.asarray(Dkm).copy()
    b = np.floor((a - rng.uniform(0, width)) / width).astype(int)
    order = np.argsort(b, kind="stable")
    bs = b[order]
    cuts = np.flatnonzero(np.diff(bs)) + 1
    for grp in np.split(order, cuts):
        D[grp] = D[rng.permutation(grp)]
    return D


def shuffle_sizes_jitter(a, Dkm, rng, width=0.04):
    """Structured null without bin edges: sort objects by a + U(-width/2, width/2) and hand the
    D values (in a-order) to that jittered order.  Each D moves by ~width/3 in a on average, so
    large-scale a-D gradients are kept while borders sharper than ~width are smeared out."""
    a = np.asarray(a); D = np.asarray(Dkm)
    order_true = np.argsort(a, kind="stable")
    order_jit = np.argsort(a + rng.uniform(-width / 2, width / 2, len(a)), kind="stable")
    out = np.empty_like(D)
    out[order_jit] = D[order_true]
    return out


def local_excess(res, null_maps):
    """Per-cell comparison with a structured null: (z_real - mean_null) / std_null at each (a_c, K),
    using z-maps from C3 realisations.  Removes location-dependent background structure (edges,
    resonances, halos) that inflates the raw z at fixed places in the plane."""
    Zn = np.stack(null_maps)
    mu = np.nanmean(Zn, 0); sd = np.nanstd(Zn, 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (res["z"] - mu) / np.maximum(sd, 0.5)


def prominence(res, i, k, da=(0.03, 0.06), dlogK=0.25, key="z"):
    """Peak height minus the best z found 0.03-0.06 au away in a_c (any K within +-dlogK).
    Ridges from large-scale gradients have low prominence; localised V's high."""
    Z = res[key]; ac = res["ac"]; K = res["K"]
    far = (np.abs(ac - ac[i]) >= da[0]) & (np.abs(ac - ac[i]) <= da[1])
    nearK = np.abs(np.log10(K / K[k])) <= dlogK
    sub = Z[np.ix_(far, nearK)]
    return float(Z[i, k] - (np.nanmax(sub) if np.isfinite(sub).any() else -np.inf))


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
