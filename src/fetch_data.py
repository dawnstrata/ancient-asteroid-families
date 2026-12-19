"""Resumable fetcher for the public catalogues used by the ancient-families search.

Each target is skipped if its output file already exists (ledger = the file + ledger/fetch.json).
Writes are atomic (tmp + rename). Retries with exponential backoff. Safe to kill at any time.

Usage: caffeinate -i .venv/bin/python src/fetch_data.py [target ...]
Targets: astdys, proper25, proper25_members, sbdb, gaia_dr4_source, gaia_dr4_spectra, gaia_dr3_spectra
"""
import json, os, subprocess, sys, time, urllib.parse
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
LEDGER = ROOT / "ledger" / "fetch.json"
UA = {"User-Agent": "ancient-families-research/0.1 (github.com/dawnstrata)"}
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap"


def log(msg):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), msg, flush=True)


def ledger_set(key, val):
    d = json.loads(LEDGER.read_text()) if LEDGER.exists() else {}
    d[key] = val
    tmp = LEDGER.with_suffix(".tmp")
    tmp.write_text(json.dumps(d, indent=1))
    tmp.replace(LEDGER)


def retry(fn, tries=8, base=10):
    for k in range(tries):
        try:
            return fn()
        except Exception as e:  # noqa
            wait = base * 2 ** k
            log(f"  error {e!r}; retry {k+1}/{tries} in {wait}s")
            time.sleep(wait)
    raise RuntimeError("giving up")


def curl(url, out: Path):
    """Download with macOS system curl (it trusts the keychain; some hosts send incomplete chains)."""
    if out.exists():
        log(f"skip {out.name} (exists)")
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    part = out.with_suffix(out.suffix + ".part")

    def go():
        subprocess.run(["/usr/bin/curl", "-sSfL", "-A", UA["User-Agent"], "-C", "-", "--retry", "5",
                        "-o", str(part), url], check=True)
    retry(go)
    part.replace(out)
    ledger_set(out.name, {"url": url, "bytes": out.stat().st_size, "t": time.time()})
    log(f"got {out.name} ({out.stat().st_size/1e6:.1f} MB)")


def gaia_async(query, out: Path, fmt="csv"):
    if out.exists():
        log(f"skip {out.name} (exists)")
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    jobfile = ROOT / "ledger" / (out.name + ".job")

    def submit():
        r = requests.post(f"{GAIA_TAP}/async", headers=UA, timeout=120, allow_redirects=False,
                          data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt,
                                "PHASE": "RUN", "QUERY": query})
        loc = r.headers.get("Location")
        if not loc:
            raise RuntimeError(f"no job location, status {r.status_code}: {r.text[:300]}")
        return loc

    job = jobfile.read_text().strip() if jobfile.exists() else None
    if not job:
        job = retry(submit)
        jobfile.write_text(job)
        log(f"submitted {job}")
    while True:
        ph = retry(lambda: requests.get(job + "/phase", headers=UA, timeout=60).text.strip())
        if ph == "COMPLETED":
            break
        if ph in ("ERROR", "ABORTED"):
            jobfile.unlink()
            raise RuntimeError(f"job {ph}: " + requests.get(job + "/error", headers=UA).text[:500])
        time.sleep(20)
    part = out.with_suffix(out.suffix + ".part")

    def dl():
        with requests.get(job + "/results/result", headers=UA, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(part, "wb") as f:
                for chunk in r.iter_content(1 << 20):
                    f.write(chunk)
    retry(dl)
    part.replace(out)
    jobfile.unlink(missing_ok=True)
    ledger_set(out.name, {"query": query, "bytes": out.stat().st_size, "t": time.time()})
    log(f"got {out.name} ({out.stat().st_size/1e6:.1f} MB)")


def sbdb(out: Path):
    """JPL SBDB: H, diameter (mostly NEOWISE), albedo for all numbered asteroids with a diameter."""
    if out.exists():
        log(f"skip {out.name}")
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    q = {"fields": "spkid,pdes,H,diameter,albedo,diameter_sigma,a,e,i,class",
         "sb-kind": "a", "sb-ns": "n",
         "sb-cdata": json.dumps({"AND": ["diameter|DF"]})}
    r = retry(lambda: requests.get("https://ssd-api.jpl.nasa.gov/sbdb_query.api", params=q,
                                   headers=UA, timeout=900).json())
    import csv
    tmp = out.with_suffix(".tmp")
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(r["fields"])
        w.writerows(r["data"])
    tmp.replace(out)
    ledger_set(out.name, {"count": r["count"], "t": time.time()})
    log(f"got {out.name} ({r['count']} rows)")


def proper25_members():
    base = "https://www2.boulder.swri.edu/~davidn/Proper25/Membership/"
    idx = DATA / "proper25" / "membership_index.html"
    curl(base, idx)
    import re
    names = sorted(set(re.findall(r'href="([^"?/][^"]*)"', idx.read_text())))
    log(f"{len(names)} membership files")
    for n in names:
        curl(base + n, DATA / "proper25" / "Membership" / n)


CHUNKS = [(0, 1), (1, 15000), (15000, 40000), (40000, 80000), (80000, 130000), (130000, 200000),
          (200000, 300000), (300000, 450000), (450000, 700000), (700000, 100000000)]
CAP = 50000


def gaia_chunked(template, col, out: Path):
    """Run template with {cond} = number range, one file per chunk (ledgered), then concatenate.
    A chunk returning exactly CAP rows is split in two and redone."""
    if out.exists():
        log(f"skip {out.name} (exists)")
        return
    parts, todo = [], list(CHUNKS)
    while todo:
        lo, hi = todo.pop(0)
        f = out.parent / "chunks" / f"{out.stem}_{lo}_{hi}.csv"
        gaia_async(template.format(cond=f"{col} >= {lo} AND {col} < {hi}"), f)
        n = sum(1 for _ in open(f)) - 1
        if n >= CAP:
            log(f"  chunk {lo}-{hi} hit the {CAP} cap; splitting")
            f.rename(f.with_suffix(".capped"))
            mid = (lo + hi) // 2
            todo[:0] = [(lo, mid), (mid, hi)]
            continue
        parts.append(f)
    tmp = out.with_suffix(".tmp")
    with open(tmp, "w") as fo:
        for k, f in enumerate(parts):
            with open(f) as fi:
                head = fi.readline()
                if k == 0:
                    fo.write(head)
                fo.write(fi.read())
    tmp.replace(out)
    ledger_set(out.name, {"chunks": [str(p.name) for p in parts], "t": time.time()})
    log(f"got {out.name}")


TARGETS = {
    "astdys": lambda: curl("https://newton.spacedys.com/~astdys2/propsynth/all.famrec", DATA / "astdys" / "all.famrec"),
    "proper25": lambda: [curl("https://www2.boulder.swri.edu/~davidn/Proper25/" + f, DATA / "proper25" / f)
                         for f in ("Readme.txt", "list_of_families.txt", "proper_catalog24.dat")],
    "proper25_members": proper25_members,
    "sbdb": lambda: sbdb(DATA / "sbdb" / "sbdb_numbered_diam.csv"),
    # Gaia DR4: the archive caps results at 50,000 rows, so query in number_mp chunks (see gaia_chunked).
    "gaia_dr4_source": lambda: gaia_chunked(
        "SELECT number_mp, denomination, type, taxonomic_class, taxonomic_class_probabilities, n_spectra, "
        "extrapolated_mag, mag_phase_slope, spin_period FROM gaiadr4.sso_source WHERE n_spectra > 0 AND {cond}",
        "number_mp", DATA / "gaia" / "dr4_sso_source.csv"),
    "gaia_dr4_spectra": lambda: gaia_chunked(
        "SELECT s.number_mp, s.denomination, r.num_of_spectra, r.wavelength, r.reflectance_spectrum, "
        "r.reflectance_spectrum_error, r.reflectance_spectrum_flag FROM gaiadr4.sso_reflectance_spectrum AS r "
        "JOIN gaiadr4.sso_source AS s ON r.source_id = s.source_id WHERE r.num_of_spectra > 0 AND {cond}",
        "s.number_mp", DATA / "gaia" / "dr4_spectra.csv"),
    "gaia_dr3_spectra": lambda: gaia_async(
        "SELECT number_mp, wavelength, reflectance_spectrum, reflectance_spectrum_err, reflectance_spectrum_flag "
        "FROM gaiadr3.sso_reflectance_spectrum", DATA / "gaia" / "dr3_spectra.csv"),
}

if __name__ == "__main__":
    (ROOT / "ledger").mkdir(exist_ok=True)
    default = [t for t in TARGETS if t != 'gaia_dr3_spectra']  # DR4 supersedes DR3
    for t in (sys.argv[1:] or default):
        log(f"== {t}")
        try:
            TARGETS[t]()
        except Exception as e:  # keep going with other targets
            log(f"FAILED {t}: {e!r}")
