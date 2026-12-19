"""Q2 limits: how many ancient (3-4 Gyr) families of a given richness can hide in each stage-B sample?
For each stage-B job and injected richness N (members in the sample above D_min) at age t:
  eps   = paired excess efficiency  P(det | injected) - P(det | real map alone, same position)
  n_obs = unexplained candidates in that job (src/vet_candidates.py) whose age is within +-1 Gyr of t
          (conservatively ALL are treated as possible ghost families; no null subtraction)
  N_max(90%) = Poisson 90% upper limit on n_obs / eps        (reported only where eps >= 0.3)
This is per sample (class x region x inclination slab).  Classes overlap (dark contains C/D), so
limits are not additive across classes.
Output: results/limits_B.csv and printout.
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
ROOT = Path(__file__).resolve().parents[1]
I = pd.read_csv(ROOT / "results" / "inject_with_baseline.csv")
V = pd.read_csv(ROOT / "results" / "candidates_B_vetted.csv")
ul90 = lambda n: stats.chi2.ppf(0.90, 2 * (n + 1)) / 2
rows = []
for (job, age, N), g in I.groupby(["job", "age", "n_target"]):
    eps = g.gain.mean()
    n = int(((V.job == job) & ~V.explained & (np.abs(V.age_gyr - age) <= 1.0)).sum())
    rows.append(dict(job=job, age=age, N=N, eps=round(eps, 3), n_obs=n,
                     N_max90=round(ul90(n) / eps, 1) if eps >= 0.3 else np.nan))
L = pd.DataFrame(rows); L.to_csv(ROOT / "results" / "limits_B.csv", index=False)
T = L[(L.age >= 3)].pivot_table(index="job", columns=["age", "N"], values="N_max90")
T = T.dropna(how="all")
print("90% upper limits on the number of hidden families (only cells with eps >= 0.3):")
print(T.to_string())
print("\nsamples with ANY constraint at 3-4 Gyr:", len(T), "of", L.job.nunique())
