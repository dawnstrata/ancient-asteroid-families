"""Pre-registered detection criteria (fixed 2026-12-19, BEFORE looking at stage-B results).

Lesson from stage A: on real belt data the size-permutation (C1) threshold is exceeded almost
everywhere, so exceedance alone is not a detection.  A V-shape counts as detected at (a_c, K) if
  (1) some config x side map exceeds that config's C1 95% global-max threshold within the box
      |a - a_c| < 0.02 au, |log10 K'/K| < BOX_DLOGK, and
  (2) CONTRAST: the box max-z (over configs/sides) exceeds the CONTRAST_Q quantile of the same-K box
      max-z at all other vertices >= 0.04 au away in the same job (chance rate 1 - CONTRAST_Q).
Stage-B ghost candidates are NMS peaks of the combined map that pass (1)+(2) at their own position;
the same function is applied to injected families (at the truth) and to null maps (for the
candidate false-alarm count).
"""
import numpy as np

BOX_DA = 0.02
BOX_DLOGK = 0.3
CONTRAST_Q = 0.9
MIN_SEP = 0.04


def combined(maps, configs, sides, K, K_ref, thr):
    """Per-vertex max z over configs/sides within the K box, and per-vertex 'exceeds threshold' flag."""
    Kbox = np.abs(np.log10(K / K_ref)) < BOX_DLOGK
    nA = next(iter(maps.values())).shape[0]
    zmax = np.full(nA, -np.inf); ok = np.zeros(nA, bool)
    for c in configs:
        for sd in sides:
            Z = np.nan_to_num(maps[f"{c}_{sd}"], nan=-np.inf)
            zk = np.max(np.where(Kbox[None, :], Z, -np.inf), 1)
            zmax = np.maximum(zmax, zk)
            ok |= zk >= thr[c]
    return zmax, ok


def detect(maps, ac, K, configs, sides, thr, ac_ref, K_ref):
    """Return (detected, box_z, contrast_fraction)."""
    zmax, ok = combined(maps, configs, sides, K, K_ref, thr)

    def box(a):
        w = np.abs(ac - a) < BOX_DA
        return (zmax[w].max() if w.any() else -np.inf), (ok[w].any() if w.any() else False)
    zb, okb = box(ac_ref)
    others = np.array([box(x)[0] for x in np.arange(ac[0], ac[-1] + 1e-9, 0.01) if abs(x - ac_ref) >= MIN_SEP])
    if len(others) < 5:
        return False, float(zb), np.nan
    frac = float(np.mean(others < zb))
    return bool(okb and zb > np.quantile(others, CONTRAST_Q)), float(zb), frac
