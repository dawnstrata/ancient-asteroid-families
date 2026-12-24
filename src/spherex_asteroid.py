"""Idea 7 pilot — SPHEREx DR1 spectrophotometry of moving asteroids (forced PSF photometry along the
JPL Horizons track).  Feasibility only: can we measure the 3-um hydration band on dark main-belt bodies?

Method:
  1. Horizons geocentric ephemeris (daily) over the SPHEREx DR1 span; SPHEREx observes near 90 deg solar
     elongation, so only days with elongation 80-100 deg are searched.
  2. For each such day: IRSA TAP spherex.obscore query, exposures starting that day whose footprint
     contains the asteroid's position at 00h (+-0.3 deg/day drift is handled by step 3).
  3. Hourly ephemeris over the window; each exposure's cutout is centred on the position interpolated at
     its MJD-AVG; forced PSF fit (amplitude + background, inverse-variance, flagged pixels masked).
     The photometry core is adapted from the author's sibling project
     (cold_neighbours_tdwarfs/src/spherex_sed.py; same SPHEREx DR1 product conventions).
  4. Reflectance-like spectrum: flux / (solar flux at lambda) normalised at 1.0-1.3 um; 3-um band depth =
     1 - mean(2.85-3.05 um) / linear continuum between 2.2-2.5 and 3.45-3.65 um (thermal tail not
     removed: depth is a lower bound for dark bodies inside ~2.5 au).
Cutouts are streamed, never stored.  Output: results/spherex/<target>.csv (one row per exposure).
Usage: .venv/bin/python src/spherex_asteroid.py TARGET [TARGET ...]     (Horizons designations, e.g. 51 142)
"""
import csv, io, os, re, sys, time, warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import map_coordinates
from scipy.interpolate import RegularGridInterpolator
from matplotlib.path import Path as MPath  # top-level: lazy import raced in threads

warnings.simplefilter("ignore", FITSFixedWarning)
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "spherex"; OUT.mkdir(parents=True, exist_ok=True)
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"; CUT = "https://irsa.ipac.caltech.edu/ibe/cutout"
HOR = "https://ssd.jpl.nasa.gov/api/horizons.api"
PIXSR = (6.15 / 206264.806) ** 2
BAD = 1 | 2 | 4 | 64 | 512 | 1024 | 2048 | 32768 | 131072 | 524288 | 33554432 | 67108864 | 134217728
DX0, DY0 = -0.05, -0.25
SPAN = ("2025-05-01", "2026-12-22")   # obscore: DR1 MJD 60789.75-61174.5, QR3 61174.5-61367.0 (span extended 2026-12-24 for QR3)
UA = {"User-Agent": "ancient-families-research/1.0"}


def get(url, **kw):
    for i in range(5):
        try:
            r = requests.get(url, headers=UA, **kw); r.raise_for_status(); return r
        except requests.RequestException:
            time.sleep(5 * 2 ** i)
    raise RuntimeError(url)


def horizons(target, start, stop, step):
    q = dict(format="json", COMMAND=f"'{target};'", EPHEM_TYPE="OBSERVER", CENTER="'500@399'", START_TIME=f"'{start}'",
             STOP_TIME=f"'{stop}'", STEP_SIZE=f"'{step}'", QUANTITIES="'1,9,19,20,23,24'", ANG_FORMAT="DEG",
             OBJ_DATA="NO", CSV_FORMAT="YES", TIME_TYPE="UT", CAL_FORMAT="JD")
    r = get(HOR, params=q, timeout=300).json()["result"]
    rows = [l.split(",") for l in r[r.index("$$SOE") + 5:r.index("$$EOE")].strip().splitlines()]
    # columns: JD, blank, blank, RA, DEC, APmag, S-brt, r, rdot, delta, deldot, S-O-T, /r, S-T-O
    out = []
    for x in rows:
        x = [v.strip() for v in x]
        out.append(dict(jd=float(x[0]), ra=float(x[3]), dec=float(x[4]), V=float(x[5]) if x[5] not in ("", "n.a.") else np.nan,
                        r=float(x[7]), delta=float(x[9]), elong=float(x[11]), phase=float(x[13])))
    return out


def l2path(obs_id, band, url=None):
    # url: obscore access_url (needed for quick-release collections such as spherex_qr3; the DR1-only
    # datalink ID used before 2026-12-24 returned an empty table for them, so those exposures were skipped)
    det = band.split("-D")[-1]
    u = url or f"https://irsa.ipac.caltech.edu/datalink/links/spherex?ID=ivo://irsa.ipac/spherex_dr1?{obs_id}/D{det}"
    t = get(u, timeout=120).text
    m = re.search(r"spherex/[a-z0-9_]+/level2/[^\s<\"']+?\.fits", t)   # dr1, qr3, ... release directories
    return m.group(0) if m else None


def psf_native(epsf, fx, fy, n=7):
    ov = 5; c = (epsf.shape[0] - 1) / 2
    yy, xx = np.mgrid[0:n, 0:n] - (n - 1) / 2
    return map_coordinates(epsf, [c + (yy - fy) * ov, c + (xx - fx) * ov], order=1, cval=0.0)


def photometry(row, track):
    path = l2path(row["obs_id"], row["energy_bandpassname"], row.get("access_url"))
    if not path:
        return None
    jd0 = float(row["t_min"]) + 2400000.5
    ra0 = np.interp(jd0, track["jd"], track["ra"]); de0 = np.interp(jd0, track["jd"], track["dec"])
    try:
        h = fits.open(io.BytesIO(get(CUT, params=dict(ra=ra0, dec=de0, size=0.03, path=path), timeout=300).content))
    except Exception:
        return None
    im, var, fl = h["IMAGE"].data.astype(float), h["VARIANCE"].data.astype(float), h["FLAGS"].data
    hd = h["IMAGE"].header; mjd = h["VARIANCE"].header.get("MJD-AVG") or hd.get("MJD-AVG"); jd = mjd + 2400000.5
    ra = np.interp(jd, track["jd"], track["ra"]); de = np.interp(jd, track["jd"], track["dec"])
    w = WCS(hd); x, y = (float(v) for v in w.all_world2pix(ra, de, 0))
    ix, iy = int(round(x)), int(round(y)); fx, fy = x - ix, y - iy; n = 7; hw = 3
    if not (hw <= ix < im.shape[1] - hw and hw <= iy < im.shape[0] - hw):
        return None
    wa = WCS(hd, key="A"); xd, yd = (float(v) for v in wa.all_pix2world(x, y, 0))
    wt = h["WCS-WAVE"].data; gx = wt["X"][0] - 1; gy = wt["Y"][0] - 1; vals = wt["VALUES"][0]
    lam = float(RegularGridInterpolator((gy, gx), vals[:, :, 0], bounds_error=False, fill_value=None)((yd, xd)))
    e = h["EPSF"].data; k = int(np.argmin(np.hypot(e["XCENTER"] - xd, e["YCENTER"] - yd)))
    P = psf_native(np.array(e["EPSF"][k]).reshape(33, 33), fx, fy, n); norm = np.array(e["EPSF"][k]).sum() / 25.0
    D = im[iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]; V = var[iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]
    F = fl[iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]
    good = np.isfinite(D) & np.isfinite(V) & (V > 0) & ((F & BAD) == 0)
    if good.sum() < 25 or good[hw - 1:hw + 2, hw - 1:hw + 2].sum() < 8:
        return dict(obs_id=row["obs_id"], coll=row.get("obs_collection", ""), jd=jd, lam_um=lam, ok=0)
    wgt = 1 / V[good]; E = np.array(e["EPSF"][k]).reshape(33, 33)
    def fit(dx, dy):
        Pm = psf_native(E, fx + dx, fy + dy, n)
        A = np.vstack([Pm[good], np.ones(good.sum())]).T
        cov = np.linalg.inv(A.T @ (A * wgt[:, None])); p = cov @ (A.T @ (D[good] * wgt))
        return float((((D[good] - A @ p) ** 2) * wgt).sum()), p, cov
    c0, p0, _ = fit(0.0, 0.0)
    # free sub-pixel centroid (ephemeris/WCS offsets of ~0.4 px bias fluxes of this undersampled PSF):
    # grid search +-1.2 px, then a local refinement; offsets are reported so they can be checked
    # search is centred on the systematic offset measured on bright targets (51, 24, 10, 142: dx -0.05, dy -0.25 px)
    # and limited to +-0.4 px, so faint targets cannot lock onto brighter neighbours (2322 did at +-1.2 px)
    g = np.arange(-0.4, 0.41, 0.1); best = min(((fit(DX0 + a, DY0 + b)[0], DX0 + a, DY0 + b) for a in g for b in g))
    g2 = np.arange(-0.15, 0.151, 0.05); best = min(((fit(best[1] + a, best[2] + b)[0], best[1] + a, best[2] + b) for a in g2 for b in g2))
    chi, (amp, bkg), cov = fit(best[1], best[2])[0], *fit(best[1], best[2])[1:]
    f = amp * norm * 1e12 * PIXSR; ef = np.sqrt(cov[0, 0]) * norm * 1e12 * PIXSR
    chi2 = chi / max(good.sum() - 4, 1)
    i = int(np.argmin(np.abs(np.array(track["jd"]) - jd)))
    return dict(obs_id=row["obs_id"], coll=row.get("obs_collection", ""), jd=round(jd, 5), lam_um=round(lam, 4), flux_uJy=round(f, 3), eflux_uJy=round(ef, 3),
                chi2r=round(chi2, 2), chi2r_fixed=round(c0 / max(good.sum() - 2, 1), 2), flux_fixed_uJy=round(p0[0] * norm * 1e12 * PIXSR, 3),
                dx=round(best[1], 2), dy=round(best[2], 2), r=track["r"][i], delta=track["delta"][i], phase=track["phase"][i], ok=1)


def _inside(region, ra, de):
    """Point-in-footprint test in a gnomonic projection about the point. region: 'POLYGON ICRS ra dec ...'."""
    v = np.array([float(x) for x in region.replace("POLYGON", "").replace("ICRS", "").split()]).reshape(-1, 2)
    r0, d0 = np.radians(ra), np.radians(de); r, d = np.radians(v[:, 0]), np.radians(v[:, 1])
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    if (c <= 0).any():
        return False
    x = np.cos(d) * np.sin(r - r0) / c; y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c
    return bool(MPath(np.c_[x, y]).contains_point((0.0, 0.0)))


def candidates(days, alltrack):
    """Exposures containing the asteroid: one TAP query per block of <= 4 consecutive days (exposure centres
    within the block's track span + 2.8 deg, i.e. the detector half-diagonal plus margin), then an exact local
    footprint test at the asteroid position interpolated to each exposure's start time.  Replaces one query
    per day (2026-12-23: IRSA TAP queries took 6-20 s each under load)."""
    blocks, cur = [], []
    for d in sorted(days, key=lambda d: d["jd"]):
        if cur and (d["jd"] - cur[-1]["jd"] > 1.5 or d["jd"] - cur[0]["jd"] > 3.5):
            blocks.append(cur); cur = []
        cur.append(d)
    if cur:
        blocks.append(cur)
    jd = np.array([p["jd"] for p in alltrack]); ra = np.unwrap(np.radians([p["ra"] for p in alltrack])); de = np.array([p["dec"] for p in alltrack])
    def q(b):
        v = np.array([[np.cos(np.radians(x["dec"])) * np.cos(np.radians(x["ra"])), np.cos(np.radians(x["dec"])) * np.sin(np.radians(x["ra"])), np.sin(np.radians(x["dec"]))] for x in b])
        c = v.mean(0); c /= np.linalg.norm(c); rc = np.degrees(np.arctan2(c[1], c[0])) % 360; dc = np.degrees(np.arcsin(c[2]))
        rad = np.degrees(np.arccos(np.clip(v @ c, -1, 1))).max() + 2.8
        m0, m1 = b[0]["jd"] - 2400000.5 - 0.5, b[-1]["jd"] - 2400000.5 + 0.5
        Q = (f"SELECT obs_id, energy_bandpassname, t_min, s_region, obs_collection, access_url FROM spherex.obscore WHERE t_min BETWEEN {m0} AND {m1} "
             f"AND CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{rc},{dc},{rad}))=1")
        rows = list(csv.DictReader(io.StringIO(get(TAP, params=dict(QUERY=Q, FORMAT="csv"), timeout=900).text)))
        out = []
        for r in rows:
            t = float(r["t_min"]) + 2400000.5
            if _inside(r["s_region"], float(np.degrees(np.interp(t, jd, ra)) % 360), float(np.interp(t, jd, de))):
                out.append(r)
        return out
    with ThreadPoolExecutor(3) as pool:
        return [r for rows in pool.map(q, blocks) for r in rows]


# optional restriction to some collections (e.g. SPHEREX_COLLS=spherex_qr3,spherex_qr3_deep) with an output suffix,
# so a later release can be added as a supplement without redoing DR1
COLLS = [c for c in os.environ.get("SPHEREX_COLLS", "").split(",") if c]
SUFFIX = os.environ.get("SPHEREX_SUFFIX", "")


def run(target):
    fo = OUT / f"{target}{SUFFIX}.csv"
    if fo.exists():
        print(target, "done already"); return
    day = horizons(target, *SPAN, "1 d")
    days = [d for d in day if 80 <= d["elong"] <= 100]
    print(target, f"{len(days)} days near quadrature (V {np.nanmedian([d['V'] for d in days]):.1f})", flush=True)
    ex = candidates(days, day)
    if COLLS:
        ex = [r for r in ex if r["obs_collection"] in COLLS]
    print(target, len(ex), "candidate exposures", flush=True)
    if not ex:
        open(fo, "w").write("none\n"); return
    jds = sorted(float(r["t_min"]) + 2400000.5 for r in ex)
    track = {k: [] for k in ("jd", "ra", "dec", "r", "delta", "phase")}
    for a, b in _windows(jds):
        for p in horizons(target, f"JD{a - 0.5:.4f}", f"JD{b + 0.5:.4f}", "1 h"):
            for k in track:
                track[k].append(p[k])
    o = np.argsort(track["jd"]); track = {k: list(np.array(v)[o]) for k, v in track.items()}
    def safe(r):
        try:
            return photometry(r, track)
        except Exception:
            return None
    with ThreadPoolExecutor(8) as pool:
        res = [r for r in pool.map(safe, ex) if r]
    if len(res) < 0.5 * len(ex):  # mostly failed cutouts (archive trouble): leave no file so it is retried
        raise RuntimeError(f"only {len(res)} of {len(ex)} exposures processed")
    with open(fo, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(dict.fromkeys(k for r in res for k in r))); w.writeheader(); w.writerows(res)
    print(target, sum(r["ok"] for r in res), "good photometry points", flush=True)


def _windows(jds, gap=3.0):
    out = [[jds[0], jds[0]]]
    for j in jds[1:]:
        if j - out[-1][1] > gap:
            out.append([j, j])
        else:
            out[-1][1] = j
    return out


def summarise(target):
    import pandas as pd
    d = pd.read_csv(OUT / f"{target}.csv"); d = d[(d.ok == 1) & (d.flux_uJy > 0)]; d = d[d.chi2r < 5 * d.chi2r.median()]      # drop gross outliers (bright sources have chi2r >> 1 from PSF mismatch)
    # solar spectrum: 5778 K blackbody (F_nu) -> reflectance proxy; normalise at 1.0-1.3 um
    lam = d.lam_um.values; bb = lam ** -3 / (np.exp(14388 / (lam * 5778)) - 1)
    R = d.flux_uJy.values / bb; R /= np.median(R[(lam > 1.0) & (lam < 1.3)])
    def band(a, b):
        k = (lam > a) & (lam < b); return (np.median(R[k]), 1.2533 * np.std(R[k]) / np.sqrt(k.sum()), int(k.sum())) if k.sum() >= 3 else (np.nan, np.nan, int(k.sum()))
    c1, c2, bd = band(2.2, 2.5), band(3.45, 3.65), band(2.85, 3.05)
    cont = c1[0] + (c2[0] - c1[0]) * (2.95 - 2.35) / (3.55 - 2.35)
    depth = 1 - bd[0] / cont
    print(f"{target}: {len(d)} points; R(2.2-2.5) {c1[0]:.2f}±{c1[1]:.2f} (n={c1[2]}), R(2.85-3.05) {bd[0]:.2f}±{bd[1]:.2f} (n={bd[2]}), "
          f"R(3.45-3.65) {c2[0]:.2f}±{c2[1]:.2f} (n={c2[2]}); 3-um band depth (lower bound) {depth:.2f}; "
          f"scatter of R within 1.0-1.3 um {np.std(R[(lam > 1.0) & (lam < 1.3)]):.2f}")


def plot(targets, out=ROOT / "docs" / "spherex_asteroids.png"):
    import pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(len(targets), 1, figsize=(7, 2.3 * len(targets)), sharex=True); ax = np.atleast_1d(ax)
    for a, t in zip(ax, targets):
        d = pd.read_csv(OUT / f"{t}.csv"); d = d[(d.ok == 1) & (d.flux_uJy > 0)]; d = d[d.chi2r < 5 * d.chi2r.median()]
        lam = d.lam_um.values; bb = lam ** -3 / (np.exp(14388 / (lam * 5778)) - 1); R = d.flux_uJy.values / bb
        R /= np.median(R[(lam > 1.0) & (lam < 1.3)])
        a.plot(lam, R, ".", ms=3, color="0.6")
        b = np.arange(0.75, 5.0, 0.1); c = [np.median(R[(lam >= x) & (lam < x + 0.1)]) if ((lam >= x) & (lam < x + 0.1)).sum() >= 2 else np.nan for x in b]
        a.plot(b + 0.05, c, "-o", ms=3, color="k", lw=1); a.axvspan(2.85, 3.05, color="tab:blue", alpha=0.12)
        a.set_ylim(0, 3); a.set_ylabel("reflectance\n(norm. 1.0-1.3 um)"); a.text(0.02, 0.85, t, transform=a.transAxes)
    ax[-1].set_xlabel("wavelength (um); shaded = 3-um hydration band; rise beyond ~3.5 um = thermal emission")
    fig.tight_layout(); fig.savefig(out, dpi=130)


def _batch_one(t):
    try:
        run(t); return t, "ok"
    except Exception as e:
        return t, "FAILED " + repr(e)[:150]


if __name__ == "__main__":
    if sys.argv[1] == "batch":          # batch TARGETFILE NPROC : resumable (a target is done when its CSV exists)
        # each target runs in its own subprocess with a hard time limit: a hung connection on 2026-12-23
        # stalled the thread-pool version for 10 h; a timed-out target is retried at the end of the list once
        import subprocess
        from concurrent.futures import ThreadPoolExecutor as TPE
        ts = [l.split()[0] for l in open(sys.argv[2]) if l.strip() and not l.startswith("#")]
        ts = [t for t in ts if not (OUT / f"{t}{SUFFIX}.csv").exists()]
        print(len(ts), "targets to do", flush=True)
        def sub(t):
            try:
                r = subprocess.run([sys.executable, "-W", "ignore", __file__, t], capture_output=True, text=True, timeout=1800)
                keep = [l for l in r.stdout.splitlines() if l.startswith(t + " ")]
                return t, ("ok" if (OUT / f"{t}{SUFFIX}.csv").exists() else "FAILED") + " | " + " | ".join(keep)
            except subprocess.TimeoutExpired:
                return t, "TIMEOUT"
        retry = []
        with TPE(int(sys.argv[3])) as pool:
            for t, st in pool.map(sub, ts):
                print(time.strftime("%F %T"), t, st, flush=True)
                if st == "TIMEOUT":
                    retry.append(t)
        for t in retry:
            print(time.strftime("%F %T"), t, "retry", sub(t)[1], flush=True)
        print("ALL DONE", flush=True); sys.exit()
    if sys.argv[1] == "plot":
        plot(sys.argv[2:]); sys.exit()
    if sys.argv[1] == "summary":
        for t in sys.argv[2:]:
            summarise(t)
    else:
        for t in sys.argv[1:]:
            try:
                run(t)
            except Exception as e:          # one target's outage must not kill the batch; rerun later (resumable)
                print(t, "FAILED", repr(e)[:200], flush=True)
