"""Chance-detection baseline for the injection grid: apply criteria.detect at the injection truth
positions (a_c, K) of results/inject/<job>.csv but on the REAL stage-B map (no injection).
The excess efficiency eps - baseline is what an injected family adds.
Output: results/inject_baseline.csv (one row per injection, column base_detected)."""
import glob, json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import run_scan as R, criteria as CR
ROOT = Path(__file__).resolve().parents[1]
rows = []
for f in sorted(glob.glob(str(ROOT / "results" / "inject" / "*.csv"))):
    job = Path(f).stem; I = pd.read_csv(f)
    fj = ROOT / "results" / "scan" / "B" / f"{job}.json"; info = json.loads(fj.read_text())
    thr = {c: info["results"][c]["thr95"] for c in R.CONFIGS}
    Z = np.load(fj.with_suffix(".npz")); ac = Z["ac"]
    maps = {f"{c}_{sd}": Z[f"{c}_{sd}"] for c in R.CONFIGS for sd in R.SIDES}
    I["base_detected"] = [CR.detect(maps, ac, R.K_GRID, R.CONFIGS, R.SIDES, thr, a, k)[0] for a, k in zip(I.ac, I.K)]
    I["job"] = job; rows.append(I)
    print(job, round(I.detected.mean(), 2), round(I.base_detected.mean(), 2), flush=True)
pd.concat(rows).to_csv(ROOT / "results" / "inject_baseline.csv", index=False)
