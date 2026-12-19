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

## 2026-12-19 (later) — user OK'd the plan; M1/M2 work
- User approved PLAN.md and supplied the Delbo et al. 2017 Science PDF (kept outside the repo, not
  redistributed). From it:
  - Ancient dark family: vertex 2.366 au, slope 0.59 km⁻¹ au⁻¹ in the 1/D = K|Δa| convention, so our
    K = 1.69 au km; pV = 0.055.
  - The signal is the INWARD leg plus a void of dark bodies (2.15 < a < 2.366, 8 < D < 50 km)
    containing only (1492) Oppolzer.
  - Eulalia (2.49, K_F 1.7) and Polana (2.42, K_F 1) also appear in their map.
- Ferrone 2023 TeX source (arXiv):
  - Lobes are offset by a_w = 0.021–0.056 au in a.
  - Score N_int²/N_ext; age t ≈ 1 Gyr (C/1e-4 au)(a_c/2.5)²(ρ/2.5); C = √pV/(1329 K_F).
  - Coded as `vs.age_gyr`; reproduces both of Ferrone's worked numbers (1.9 Gyr and 4.3 Gyr).
- Gaia DR4 fetch complete: 100,648 spectra (100,517 numbered), chunked under the 50k row cap.
- Filter v2 (`src/vshape.py`):
  - `mode="aw"`: Bolin/Delbo/Ferrone lobes.
  - `void=True`: exterior = whole region beyond the border.
  - `shuffle_sizes_jitter`: smooth local permutation (replaces fixed-bin local shuffle, whose bin
    edges can create steps).
  - `local_excess`: per-cell comparison with the structured null.
  - `prominence`: ridge diagnostic.
- Known-family removal by V envelope (`src/families.py`):
  - 241 census families; envelope in H, so diameters are not needed.
  - Restricted to each family's 3σ (e, sin i) cloud.
  - Flags 58% of main-belt objects (catalogued members: 33%).
  - Uses the full overlapping memberships: the first version lost 70% of Flora to de-duplication.
- M1 classes (`src/classes.py`):
  - Gaia DR4 slope (480–770 nm), 1-µm band index and SNR, with thresholds calibrated on census
    families.
  - Purity: C/B → C 84–90%, V → V 85%, E → X 84%, K → X 68%, S → S 71% (S → X 17%).
  - New class "Sd": dark by WISE but red with a 1-µm band → likely S-type interloper (235 objects).
- M2 results (`results/m2/`):
  - Both blind scans (binomial z and Delbo's own N_in²/N_out score) put Polana (2.41/0.95) and
    Eulalia (2.49/0.56) at the top, as in Delbo's map.
  - The Delbo 2017 family is NOT a significant peak in a blind scan with either statistic:
    - binomial z ≤ 2.9, empirical p ≥ 0.13;
    - Delbo's score: local p = 0.17–0.85, global p = 1;
    - this holds with and without family removal and for every a_w.
  - Void test at the published location (a posteriori):
    - albedo-only sample: 4 bodies in the void, against 7.9 expected under size permutation
      (P = 0.088);
    - **all 4 are spectrally S-like in Gaia DR4** (including Oppolzer and the Flora member 5237);
    - after removing "Sd" interlopers: **0 against 6.3 expected, P = 0.0012**.
  - Jittered local null (0.05 au): P = 0.33. This null keeps structure wider than about 0.05 au, so it
    cannot test a 0.2 au-wide void. Use it only for narrow artefacts.
  - Ferrone 2023 S-family: best z = 3.45–3.58 at a_w ≤ 0.03 (Nin 21–23 against Nout 2–3), right side,
    at the C1 95% level. Marginal, like their 3.4σ.
- Lesson: the narrow-lobe border statistic has little power for the oldest families. Their signature is
  a wide void beyond one leg, among the largest bodies. Composition cleaning matters: four interlopers
  out of about 1,700 objects turned the void from P = 0.09 into P = 0.001. → Add a void statistic,
  scanned blind with look-elsewhere calibration, to the main filter (next step).
- Blind void scan (`src/void_scan.py`, z_void = Poisson deficit beyond the border vs permutation
  expectation; global look-elsewhere from 100 permuted catalogues):
  - Delbo 2017 on the Gaia-cleaned dark sample: 0 bodies beyond the border against 5.1 expected,
    z_void = 2.5, **global p = 0.13–0.18**. Without cleaning: 5 against 9.1, p = 1.0.
  - The strongest blind voids are the known Polana (2.40/0.89, z = 3.9) and Eulalia (2.49/1.78)
    families.
  - Ferrone 2023 has no void signature (bright background is denser).
  - **Conclusion for M2:** Delbo's family is consistent with our data but NOT independently confirmed
    at blind significance with the present catalogues (NEOWISE/SBDB D and pV, Nesvorný 2024 proper
    elements). Composition cleaning with Gaia DR4 moves it from p = 1 to p ≈ 0.15, so spectra add real
    power. The Ferrone family is marginal: border z ≈ 3.5 at C1 95%.
  - Expectation for the belt-wide search: blind ghost detections will be marginal one by one. The main
    product will be injection-calibrated detection limits, a candidate list, and the
    planetesimal-fraction analysis.
