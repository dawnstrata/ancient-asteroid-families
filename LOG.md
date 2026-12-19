# LOG (append-only)

## 2026-12-19
- Project created at `~/Desktop/Science/ancient_families/`; git init with dawnstrata no-reply identity;
  `.venv` (Python 3.11, numpy 2.4, pandas 3.1, scipy, astropy, pyarrow).
- Disk check: 21 GB free (brief said ~29 GB). Data budget stays < 2 GB.
- Data access:
  - AstDyS `all.famrec` (104 MB) fetched.
  - Nesvorný Proper25 fetched: 1,249,051 proper orbits plus 335 family memberships. Needs macOS
    `/usr/bin/curl`, because the anaconda CA bundle fails on the host's incomplete TLS chain.
  - JPL SBDB diameters fetched (135,476 numbered).
  - PDS SBN sits behind a Cloudflare browser challenge, so NEOWISE PDS and MOC4 were not scripted;
    SBDB is the substitute.
  - VizieR TAP probe for MOVIS timed out.
- **Gaia DR4 is public** (Dec 2026) and in the archive as `gaiadr4.sso_*`: 436,551 SSOs and 100,648
  mean spectra. DR4 is used in place of DR3.
  - The first download was silently truncated at **50,000 rows** (archive cap). Switched to chunked
    queries by number_mp. The truncated files were moved to `data/gaia/truncated_50k/`, not deleted.
- Literature (`docs/LITERATURE.md`):
  - No belt-wide composition-split V-search exists.
  - Delbo 2017 and 2019 and Ferrone 2023 cover the inner belt only.
  - The Gaia DR4 families paper (arXiv 2612.04578) covers four known regions only.
  - Delbo/Avdellidou group is the obvious competitor.
- V filter (`src/vshape.py`):
  - u = |a − a_c|·D border test.
  - The first statistic (Poisson ratio) was badly miscalibrated: size-shuffled catalogues reached
    max z ≈ 12.7.
  - Replaced it with an exact conditional binomial test, using the analytic size-permutation
    expectation, n ≥ 15. Shuffled max z is now ≈ 3.5–3.8.
- Feasibility, dark inner belt (N = 8,069):
  - Nysa-Polana recovered blind as the top peak (z = 13.3).
  - Erigone recovered at z = 6.3 with w = 0.40. With w = 0.25 it reaches only z = 3.9 → the plan
    scans both w values.
  - Delbo 2017 ghost NOT recovered (z ≈ 3).
  - Stage B shows a diagonal ridge (K ≈ 1, a_c 2.39–2.49) plus significant anti-V signal (z up to
    10.7 against shuffle 95% of 4.4) → structured non-family a–D background. A structured null and
    ridge rejection are needed.
  - Injection recovery of K = 1.7, 60-member dark families: 1/12.
- A pure a-axis mirror maps V onto V; it is not a null and was confirmed trivially symmetric. The
  anti-V statistic is adopted as the mirror-type control instead (PLAN §6).
