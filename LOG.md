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

## 2026-12-19 (M3) — belt-wide stage A
- Selection function (`src/selection.py`): WISE-D completeness in H is ≥ 80% to H ≈ 14 and 50% at
  H ≈ 15 in every region. Scan D_min = class D at H = 15 (15.25 inner): ~5 km dark, ~2.5–3 km bright.
  D_max = 50 km, because larger bodies are candidate planetesimals.
- `src/run_scan.py`:
  - 49 jobs (dark, bright, C, D, S, X, V × 7 region slabs); 4 configs (frac w = 0.4, a_w 0.03,
    a_w 0.056, void) × 3 sides.
  - 200 size-permuted nulls per job, about 2–6 s per realisation.
  - Stage A launched 08:32 with 6 workers.
- Recovery-table methodology (`src/recovery_table.py`), three iterations, all kept honest:
  1. Box exceedance (any cell above the shuffle 95% threshold near the reference V): boxes shifted by
     ±0.06 au "recover" 43–59%, as often as true positions. Real maps exceed the size-shuffle
     threshold almost everywhere. → **The C1 size-shuffle threshold is NOT a valid false-alarm rate on
     real belt data.**
  2. NMS peaks inside the box: still recovery ≈ shift rate (35% against 30%). Too many peaks over
     12 maps.
  3. Contrast (current): the box must clear the shuffle threshold AND beat 90% of same-K boxes at all
     other vertices ≥ 0.04 au away. Chance rate = 10% by construction.
  - Reference V = H-envelope vertex from full membership plus census C₀, not member-only fits
    (Massalia's member-only fit landed on Flora's V).
- Partial stage-A result (5 of 49 jobs, Tier B dark and bright):
  - 20% recovered (31% of n ≥ 50, K > 0.1), against 10% chance.
  - Clear for dominant families: Eos z = 22, Eunomia 10.6, Gefion, Ursula, Aegle.
  - Not for medium families in crowded planes: Flora, Vesta, Baptistina and Nysa-Polana in the bright
    inner belt, where overlapping V's fill the plane.
  - Adeona's "recovery" is Eunomia's peak 0.03 au away: contamination is possible at small separations.
- **Stage A complete** (49 jobs; 09:52). Known-family recovery, contrast criterion (chance = 10%):
  - 18% of 98 family × job entries; **30% of the criterion set** (n ≥ 50, K > 0.1). The M3 target
    of ≥ 80% was **not met**.
  - Recovery depends strongly on members in the sample:
    - n 30–100: 4–5%, i.e. chance;
    - n 100–300: 12%;
    - n > 300: 50%.
  - Recovered (z = 3.4–22): Eos (in 5 class samples), Eunomia, Themis, Koronis, Hygiea, Gefion,
    Ursula, Aegle, Dora. These are mostly old, populous families (by age bin: > 2 Gyr 44%,
    < 300 Myr 0%).
  - Adeona's "recovery" is Eunomia contamination.
  - Spectral (Tier A) samples are no better than albedo-only (Tier B) in stage A. Purer classes also
    mean fewer members.
  - Implication: in crowded planes, the V filter detects families with ≳ 300 members above D_min. A
    Delbo-sized ghost (~60 members above 5 km) is below this sensitivity unless the plane is
    uncrowded. The stage-B injection grid measures this properly.
- Pre-registered stage-B criteria written to `src/criteria.py` and PLAN §9c before stage B ran.
- Chain launched (`src/chain_M3_M5.sh`, PID in `ledger/chain.pid`): stage B → candidates (with 20
  null catalogues per job) → injection grid (20 reps × 32 cells per job). Smoke-tested on a scratch
  copy first.
- 2026-12-19 12:10: paused by user. Stage B + candidates done (75 candidates); injection grid 13/49 jobs.

## 2026-12-19 (afternoon) — Delbo checks
- Resumed the chain (injection grid; stage A/B skipped as done).
- **Delbo test 1: spin sense** (`src/delbo_spin.py`, pre-registered in its docstring). Spin data: VizieR
  (CDS main site down; Harvard mirror): Ďurech DR3, Lowell and ATLAS; 9,305 consistent-sign poles.
  - Positive control: inward sides of known families are 68% retrograde (917/1349) against 29%
    (380/1307) on the outward sides; p ~ 1e-91. The test has power.
  - H1: non-family dark bodies with a < 2.366 inside Delbo's V are 85% retrograde (23/27). Bright
    bodies in the same place are 47% (103/217). Fisher p = 1.4e-4; binomial against 0.5 gives
    p = 1.6e-4. With no |β| cut: 24/28, p = 7e-5.
  - H1b: u/K ≥ 0.5 is 4/4 retrograde (tiny n).
- Test 1b, exploratory and done after seeing test 1 (`src/delbo_spin_step.py`): a likelihood step
  model for the retrograde-to-prograde switch, scanned over a_c.
  - Dark: best a_c = 2.356 (1σ 2.348–2.372), ΔlnL = 8.1, global p = 0.003 against reassigned spin
    signs. ΔlnL is 0.0 at Polana's 2.42 and −2.2 at Eulalia's 2.49.
  - **So the retrograde excess is NOT leftover Polana or Eulalia halo. Spin data alone recover
    Delbo's vertex.**
  - Bright: its own step at 2.204 (likely a Flora/Baptistina-region halo; not investigated).
  - Literature: Athanasopoulos+ 2022 already found 31/46 retrograde (P 1.3%). Ours is an independent
    re-test with a positive control, a bright control and the vertex location. Samples partly overlap.
- **Delbo tests 2+3: targeted single-hypothesis test** (`src/delbo_targeted.py`, pre-registered).
  Fixed V: a_c = 2.366, K = 1.69, inward leg, a_w = 0.056.
  - W5 (WISE dark, 5–50 km, N = 1663): void 0 bodies against 4.4 expected (z_void 2.2).
    Size-permutation p = 0.001. **Position null: 0 of 65 other vertices (same K, with 2.366, Polana
    and Eulalia ±0.03 excluded) reach it**; their 95th percentile is z = 1.6. Positions are
    correlated, so this means roughly p ≲ 0.02–0.1.
  - W3 (3–50 km): void 0 against 9.9 expected (z 3.9), but position-null p = 0.09 (95th percentile
    z = 5.8). Below ~5 km, WISE incompleteness makes deep "voids" at many positions. **Only the D > 5
    km test is clean.**
  - HX3 (W3 plus Gaia-only spectral-dark bodies with D from H): adds only 192 bodies, same result.
    **Test 2 (extending to small bodies) gives no gain**: the Gaia-only dark selection has ~30%
    completeness, and the new bodies fall where WISE is already incomplete.
  - N3 bright control at 2.366 (K scaled to 0.83): strong anti-void. Bright inner families fill
    that region, so the void is not a generic dynamical feature at 2.366. Ferrone's bright family
    shares this a_c, so this is context only.
- **Delbo test 4: Gaia spectral coherence** (`src/delbo_spectra.py`, pre-registered).
  - The LEG (non-family dark, a < 2.366, inside the V; n = 428) is spectrally distinct from
    Nysa-Polana: slope KS p = 9e-14, band1 p = 5e-11. It also differs from Erigone. This argues
    against a Polana-halo origin, consistent with test 1b.
  - It is NOT more coherent than the background: the slope IQR is wider than for the outward-side
    dark bodies (99.9% of same-n draws are narrower).
  - The retrograde-spin LEG subset (n = 23) is indistinguishable from the LEG as a whole.
  - As expected beforehand, this test is weak. The LEG is mostly small bodies, which are likely
    family members mixed with background.
- **Overall Delbo verdict (our data):**
  - Two independent lines support a real ancient dark family with vertex ≈ 2.36:
    1. spin sense: 85% retrograde; the step location is recovered at 2.356 without assuming it;
       global p = 0.003;
    2. the targeted void at D > 5 km beats every other vertex position.
  - The blind V/void search still cannot find it. That is consistent with the injection efficiency
    (~10% at 4 Gyr and N = 60).
  - Spectra are uninformative.
  - Caveats: only 27 dark bodies have spins; the spin samples overlap with Athanasopoulos+ 2022; we
    ran no full dynamical simulation of the inner belt.

## 2026-12-19 (evening) — M4: injections, vetting, limits
- Chain finished 17:32. Injection grid: 41 stage-B samples × 640 injections = 27,264 (8 samples too
  small, skipped).
- **Chance baseline matters** (`src/inject_baseline.py`). Applying the detection rule at the same
  positions on the real map, with nothing injected, "detects" 0–61% depending on the sample. The
  useful quantity is the paired excess efficiency ε = P(det | inj) − P(det | none).
  - ε, belt average, by age and members in the sample:

    | Members | 1 Gyr | 2 Gyr | 3 Gyr | 4 Gyr |
    |---|---|---|---|---|
    | 15 | 0.06 | 0.02 | 0.01 | 0.00 |
    | 30 | 0.16 | 0.08 | 0.04 | 0.01 |
    | 60 | 0.36 | 0.21 | 0.11 | 0.06 |
    | 120 | 0.57 | 0.37 | 0.22 | 0.13 |

  - Good sensitivity to old families only in uncrowded samples: S outer (ε at 4 Gyr, N ≥ 60:
    0.60), D middle/outer (0.30–0.36).
  - About zero sensitivity at 3–4 Gyr in the inner belt (all classes, including dark: Delbo-like
    families are undetectable blind; consistent with M2) and in bright/S middle.
- **Candidates** (`src/vet_candidates.py`): 75 real against 6.4 ± 1.5 in the 20 null catalogues per
  job. They group into 47 features (the same feature appears in several class samples).
  - 20 explained by: a resonance (7:2, 10:3, 3:1, 8:3, 5:2, 7:3, 9:4, 2:1 within 0.015 au); a
    region edge; or an implied age > 4.6 Gyr.
  - "Near a known family vertex" was dropped as an explanation: it fires at the chance rate (83% for
    real candidates against 84% at random positions; strict K-matched version 28% against 22%).
  - **27 unexplained features.** Most are young (0.4–2 Gyr). Ones at ≥ 3 Gyr: outer 3.117 (C/dark,
    3.4 Gyr, 4 configs); inner 2.275 (X, 3.9 Gyr, 1 config); inner 2.219 (bright, 3.9); middle
    2.743 (S, 3.1).
  - Inner 2.41 (C/dark/V) is probably the residual Nysa-Polana halo. Inner bright 2.17–2.24 is
    probably residual Flora/Baptistina.
- **Limits** (`src/limits.py`, `results/limits_B.csv`). The 90% upper limit on hidden families is
  Poisson-UL(unexplained candidates of matching age ± 1 Gyr) / ε, reported where ε ≥ 0.3. All
  candidates are conservatively treated as possible ghosts.
  - Constraints at 3–4 Gyr exist in only 16 of 41 samples.
  - Examples: S outer, fewer than ~3 hidden 4 Gyr families with ≥ 120 members above D_min per slab;
    D middle/outer, fewer than ~3–8; C middle, fewer than ~5–7.
  - No constraint in the inner belt or for bright/S middle.
  - Honest summary: the V-shape method constrains ancient families only where the plane is
    uncrowded. Belt-wide counts of ≥ 3 Gyr families are not constrained.
- 2026-12-19 night:
  - Deleted the superseded data/gaia/truncated_50k (64 MB) and data/gaia/chunks (130 MB), with the
    user's OK.
  - Repo published: github.com/dawnstrata/ancient-asteroid-families.
  - Figures (`src/figures.py`): recovery, sensitivity, candidates, Delbo spin.
  - Vetting fix: a feature is now "explained" if ANY of its member candidates is, because the
    duplicates in different class samples have slightly different vertices. Result: 24 explained,
    23 unexplained; 4 of the unexplained at ≥ 3 Gyr. The limits use candidate-level flags and are
    unchanged.
- **Follow-up of the outer 3.117 au feature** (`src/followup_3117.py`; T1–T4 pre-registered with
  Themis-halo as the null; the Hygiea and spin-step parts are exploratory).
  - T1 orbits: only 4% of the leg (N = 2405 non-family dark bodies) lie within 3σ of Themis's
    (e, sin i) core; about the same for CTRL. Not a tight-core halo.
  - T2: the border signal is carried by bodies that are NOT Themis-like.
  - T3 spins: leg 74% retrograde (95/129); CTRL 59%.
  - T4 spectra: the leg is redder than Themis (KS p ~ 1e-35) and than Hygiea (1e-21), and bluer than
    CTRL. A mixture.
  - Exploratory Hygiea check: not a Hygiea-core halo either (4% Hygiea-like); best vertex in the
    non-Hygiea-like bodies is 3.118.
  - **Spin-step location**, non-family dark bodies, outer low-i (N = 425 spins): step at 3.122
    (1-ΔlnL range 3.122–3.126), ΔlnL = 27, global p < 0.003. Retrograde fraction runs 0.64–0.79
    for a < 3.117, then 0.45, 0.43, 0.22 and 0.03 out to 3.30. Hygiea's 3.154 is disfavoured
    (ΔlnL −8.4); Themis's 3.139 is only −2.4.
  - **Same fit on Themis's own members** (204 spins): step at 3.128 (bootstrap 68% 3.128–3.144).
    The non-family step is 3.120–3.184; P(halo step < Themis step) = 0.44; median difference
    0.004 au.
  - **Verdict:** the 3.117 feature is a real Yarkovsky divergence, but it is indistinguishable from
    **Themis's extended halo**: same spin vertex, same age (3.4 against 3.5 Gyr), same class. Its
    fragments are scattered beyond the family's (e, sin i) core, so stage B kept them. **Not an
    independent ancient family.**
  - Lesson: V-envelope removal of the oldest, largest families leaves extended halos. Several
    other unexplained features are probably halos too (inner 2.41 near Polana; bright inner
    2.17–2.24 near Flora/Baptistina).
  - The spin-step vertex test is the right tool to attribute such features.
- **Q1: born big or born small** (`src/q1_primordial.py`, pre-registered in its docstring).
  - The plan's raw "planetesimal fraction" was replaced by an acceptance-corrected **90% upper limit
    on the primordial fraction**, f_prim ≤ UL90(N_out) / (A · N_tot). A is the Monte Carlo fraction
    of a uniform-in-a background (e, sin i and pV resampled from D > 50 km bodies) that falls outside
    every family envelope.
  - Reason: a wide V absorbs nearly all small bodies near it, so a raw fraction is partly geometry.
  - This limit is conservative: every non-family body is counted as primordial.
  - Robust to the e/i source (D > 50 km bodies against non-family 20–50 km bodies) to within
    ~0.05, except the 5–10 km bins: inner-with-Delbo 0.08 against 0.23, and pristine bright.
  - **Known families only:** the primordial fraction is unconstrained (limit ≥ 1) above ~15–35 km in
    every class and region. At 5–15 km the limit is 0.45–0.9, so ≥ 10–55% of small bodies are
    known-family fragments. **Born-small is not excluded anywhere by known families alone.**
  - **Counting the Delbo 2017 family as real** (supported by the spin test): inner dark bodies
    are ≤ 8–23% primordial at 5–10 km and ≤ 10–12% at 10–15 km (90%). At 15–20 km ≤ 0.83, at
    20–35 km ≤ 0.98 (only 32–40 bodies), and unconstrained above.
    - So nearly all small dark inner-belt asteroids are family fragments: a born-big signature at
      5–15 km. It rests on Delbo's V, and the V's border was fitted to the same data. Its
      significance is the targeted void test (permutation p = 0.001; 0 of 65 positions) plus the spin
      test.
  - The transition size (where primordial bodies take over, ~35–100 km in born-big models) cannot be
    pinned: there are too few bodies at 15–50 km.
  - Elsewhere in the belt, Q1 stays open: ghost-family sensitivity at 3–4 Gyr is too low to absorb
    the non-family small bodies.

## 2026-12-19 (late) — blind spin-step search (`src/spin_scan.py`, `src/spin_attrib.py`)
- Detector: a Bernoulli step in retrograde fraction at a_c within a V of width K (retrograde inward,
  prograde outward), on dark/bright × region × slab samples. Global p comes from 500 permutations of
  the spin signs. Stage A uses all bodies; stage B uses non-family bodies.
  - Uses ~9k spin poles; D ≤ 100 km. Runs in seconds.
- Stage A: 50 peaks with p < 0.05. Under the permutation null, ≤ ~0.7 would be expected over 14
  samples. **The belt is full of spin-sense steps.**
  - **Recovery:** 89% of the 19 families with ≥ 20 spin members (86% with ≥ 50), against 63% at
    positions shifted ±0.05 au. Weak discrimination, because peaks are dense.
  - Family spin-step vertices vs census envelope vertices: median |Δ| = 0.018 au.
- Attribution (post-hoc, defined before reading the unattributed list):
  - Labels: family spin-vertex halo (class-matched, within max(0.015, 2σ_bootstrap)), resonance
    (±0.02) or edge, with chance rates from random positions.
  - Class matching was added after a dark-sample step was labelled "Vesta".
  - Stage B: 53 peaks: 20 halo (13.8 expected by chance, p = 0.07); 3 resonance (15.0 expected —
    strongly AVOIDED, p = 2e-4, so the resonance-sculpting mimic is not an issue); **30 unattributed
    against 23.8 expected (p = 0.12): no significant excess of unexplained steps.**
  - Only 19 families have enough spins for a spin vertex. "Unattributed" therefore also includes
    halos of spin-poor families.
  - **Verdict: the spin-step search finds no new ancient family beyond what chance attribution
    explains.**
- Delbo:
  - The blind search finds the dark inner-belt step at 2.372 (p < 0.002; strongest in its sample)
    without being told where to look. This is a blind spin recovery of Delbo's vertex.
  - It is labelled "halo:Nysa-Polana" because the census lumps Nysa (bright) and Polana/Eulalia
    (dark) into one complex with unknown pV. That complex's members flip at 2.356 (bootstrap 68%
    2.356–2.42), but the flip is driven by the BRIGHT (Nysa) members (63 spins; flip 2.356–2.406).
  - The DARK complex members (25 spins) flip at 2.428 (68% 2.426–2.436; weak, S = 1.7).
  - So for dark bodies the Delbo step (2.356–2.372) still does not match dark Polana, but Polana's
    own spin vertex rests on only 25 spins. Recorded as a caveat to the earlier "rules out Polana"
    claim.

## 2026-12-19 (late) — ideas roadmap + idea 1 (prograde planetesimals)
- `docs/IDEAS.md` created (7 ideas plus follow-ups, with status). CLAUDE.md now requires re-reading
  it at session start.
- **Idea 1** (`src/prograde_planetesimals.py`, pre-registered): do family-cleaned large bodies
  (candidate surviving planetesimals: not census members and outside all V envelopes) spin prograde?
  - **NULL:**
    - H1: D ≥ 50 km are 77/149 = 0.52 prograde (90% interval 0.45–0.59; p = 0.37).
    - H2: not more prograde than fragments with D ≥ 35 km (16/38 = 0.42; Fisher p = 0.19).
    - H3: no rise with D (logit slope −0.07 ± 0.20 per dex).
    - The same in every sensitivity cut (|β| ≥ 25, sin i < 0.15) and in each spin catalogue alone.
  - D ≥ 100 km: planetesimal candidates 21/36 = 0.58; parents 4/6. Consistent with the literature,
    where the prograde preference appears only for the largest bodies (r > 150 km; Ceres, Vesta;
    D > 100 km survey null p ~ 0.7%), but too few to test here.
  - **Reading:** family-cleaning does not reveal a hidden primordial prograde excess at 50–100 km.
    If pebble accretion imprinted one, collisions or YORP have erased it below ~100 km, or it was
    never there at those sizes.
  - Exploratory, post-hoc:
    - Non-family bodies of 10–35 km are more prograde than family fragments of the same size (0.56
      against 0.51; Fisher two-sided p = 0.034). A possible Yarkovsky/selection effect (outward
      drifters leave envelopes differently?); not interpreted.
    - Family parents: 28/47 = 0.60 prograde (p = 0.24).

## 2026-12-19 (late) — idea 2: obliquity clock (`src/obliquity_clock.py`, pre-registered)
- Extreme pole = |β| ≥ 50°; calibration on census-family members with census ages (2,339 bodies, 117
  families).
- C1: across 21 families with ≥ 15 spins, Spearman ρ(f_ext, log age) = +0.46 (one-sided
  p = 0.018). The youngest family (Agnia, 100 Myr) has f = 0.48; the oldest (Themis, Alauda) 0.79–0.81.
- C2 (pooled logistic, controlled for log D and log a): age coefficient +0.23 ± 0.11 (z = 2.0,
  p = 0.022). **The clock exists but is weak.** f_ext also falls with D (−0.85 ± 0.21) and rises with
  a (+3.5 ± 1.3).
- Leave-one-out dating of census families is poor: Spearman(true, clock) = +0.41 (p = 0.07); only
  57% of true ages fall inside the 68% ranges; many estimates hit the 10 Myr or 4.5 Gyr bounds.
  **Useful only as a coarse young/old discriminator.**
- Applied:
  - Delbo leg (27 spins): f_ext = 0.89, clock age ≥ 1.9 Gyr (68%; best fit at the 4.5 Gyr bound).
  - Themis-halo leg (115): f_ext = 0.79, ≥ 2.0 Gyr. Consistent with Themis's 3.5 Gyr.
  - The non-family "background" gives meaningless mixed ages that depend on region (inner 0.1 Gyr,
    outer 3.7 Gyr).
- Exploratory:
  - Delbo leg f_ext 24/27 against 58/93 for the other inner dark non-family bodies: Fisher
    one-sided p = 0.006.
  - No drift-selection bias: within known families, members far out on the legs are not more
    extreme (u/C ≥ 0.66: 0.69, against 0.73–0.74 nearer the vertex).
  - **So the Delbo leg's extreme poles are an independent sign of old age.** Together with the spin
    sense and the void, three of our tests now support an old dark family at a_c ≈ 2.36.

## 2026-12-19 (late) — idea 4 scoped: Gaia DR4 publishes spin solutions
- `gaiadr4.sso_source` has pole_lat/long (+ a second mirror solution), spin_period, errors and
  phot_inversion_flags. There is no separate spin table and no lightcurve inversion is needed.
  **55,539 pole solutions** (20,061 with a second solution), against 9,305 Ďurech poles.
- Fetched only the pole columns (55,539 rows, 10 MB) into `data/gaia/dr4_poles/`. Loader:
  `src/dr4_spins.py`.
- **Convention trap:** pole_lat is ALWAYS ≥ 0. The rotation sense is the SIGN of spin_period
  (51% negative). Signed β = pole_lat × sign(period). Read naively, sign agreement with Ďurech is
  0.53–0.56 (chance); with the sign convention it is high. pole_lat_error is a 10° floor/placeholder.
- Validation (signed β, flag 0 = 30,667 solutions; |β| ≥ 15 on both sides):
  - against Ďurech DR3 (shares Gaia photometry, not independent): 97.9% sign agreement;
  - **against the independent Lowell (95%) and ATLAS (96%) models**; median |Δβ| ≈ 9°;
  - by flag: 0 → 96%, 16 → 93%, 64 → 96% (usable); 8 → 83%, 24/32/72 → 61–70% (excluded for now).
- Gains with combined Ďurech + DR4 (flags 0/16/64, |β| ≥ 15, consistent sign):
  - 34,854 asteroids with spins; 33,345 main belt with proper elements; 23,202 with WISE D.
  - **Delbo-leg dark bodies: 26 → 190 (still 73% retrograde).**
  - Families with ≥ 20 spins: 22 → 52.
  - Non-family D ≥ 100 km: 36 → 61.
- Next: rerun every spin analysis (Delbo spin + step, blind spin-step scan and attribution, obliquity
  clock, prograde planetesimals) on the combined catalogue, with Ďurech-only as a cross-check.

## 2026-12-19 (late) — all spin analyses rerun with Ďurech + Gaia DR4 poles (36,395 asteroids)
- `delbo_spin.load_spins()` now defaults to the combined catalogue (env `SPINS=durech` for the old
  one). The old outputs are archived in `results/durech_only/`. Figures regenerated.
- **Delbo spin sense: much stronger.**
  - Dark non-family bodies on the inward leg: 146/201 = 0.73 retrograde (was 23/27); bright bodies in
    the same place 0.52. Fisher p = 2e-7; binomial p = 5e-11.
  - Positive control: 0.66 against 0.34 (p 2.5e-216).
- **Delbo step:** 2.358 au (2.354–2.372), global p < 0.003. Unchanged position, much better constrained.
- **Nysa-Polana caveat largely resolved** (`src/np_spin_vertex.py`):
  - The complex's bright members step at 2.398 (bootstrap 2.398–2.414).
  - Its dark members step at ~2.428 (n = 108, weak).
  - The earlier 2.356 bright-member step was small-sample. The dark non-family step at 2.358 is not
    the Nysa-Polana halo.
- **3.117 follow-up:**
  - Non-family dark outer-belt step moves to 3.168 (was 3.122); Themis members to 3.140 (was 3.128).
  - P(halo < Themis) = 0.17; there is also a Hygiea contribution (3.154).
  - The halo interpretation still holds but is less tight. Noted in the README.
- **Blind spin-step scan:**
  - Stage A recovers 89% of 45 spin-vertex families (shifted 74%).
  - Stage B: unattributed 30 against 26.6 expected (p = 0.28), so still no new family.
  - Resonances are avoided (7 against 15.6).
  - Delbo is again found blind (dark inner step at 2.372, labelled halo:Nysa-Polana;Erigone by
    tolerance; see the Nysa-Polana vertex check above).
- **Obliquity clock: RETRACTED as evidence.**
  - C1 with 47 families: ρ = +0.07 (p = 0.33). The same 21 families as before: ρ = +0.20 (p = 0.38).
    DR4-only poles: ρ = +0.10.
  - Leave-one-out ρ = +0.04. The earlier ρ = +0.46 was a small-sample fluctuation.
  - The pooled body-level age term is still positive (z = 2.9), but it cannot date anything.
  - Delbo leg: 0.78 extreme against 0.68 in its surroundings (p = 0.01, exploratory). Not counted.
- **Prograde planetesimals: still NULL.**
  - PL D ≥ 50: 122/236 = 0.52 (p = 0.32). Against FRAG p = 0.50. Slope +0.04 ± 0.15.
  - The earlier exploratory 10–35 km PL vs FRAG difference has vanished (0.53–0.54 against 0.50–0.53).
  - Exploratory: PL D ≥ 100 km is 38/59 = 0.64 prograde (binomial one-sided p ≈ 0.02, post-hoc). This is
    the size range where the literature reports a prograde preference. Worth a pre-registered test only
    if an independent sample appears.

## 2026-12-19 (night) — idea 3: quiet regions (`src/quiet_regions.py`) + resonance-edge sorting test (`src/edge_sorting.py`)
- **Coverage:** WISE sizes are sparse outside the main scan (Hungaria 475, Phocaea dark 76).
  Hungaria and Cybele therefore also run with D from H (single-albedo regions).
- **V-scan:**
  - Stage A recovers the Hungaria family (shifted controls fail). Sylvia, Huberta, Fukui and Ulla are
    not recovered.
  - Stage B has more candidates than nulls in HUN_H (3 vs 0.4), PHO_bright (4 vs 0.2) and CYB_H
    (3 vs 0.05). But the 4 Gyr injection excess efficiency there is ≈ 0 (the real maps already "detect"
    at random truths), so these are not informative.
  - Every candidate sits at a known vertex: Hungaria halo; Phocaea/Bezovec; Sylvia at 3.475; Fukui at
    3.383. One (CYB_H 3.311, right-side only) is at the 2:1 edge and is likely a resonance-edge
    artefact.
  - **CYB_dark (WISE):** efficiency 0.72 (N = 60) and 0.90 (N = 120) with 0 candidates (null 0.25).
    This is the first strong local limit: no hidden 4 Gyr dark family of ≥ 60 members of D ≥ 7 km
    with a V-shape in Cybele (sin i < 0.3).
- **Spin steps** (matching fixed before interpretation to require the family's sin i centre in the
  slab): none in Hungaria. Phocaea 2.406 matches the Bezovec halo. **Cybele: a strong step in
  non-family bodies at 3.418 (S = 23, p < 0.002).**
- **Resonance-edge sorting** (Hanuš et al. 2011: the inner side of a resonance is prograde-rich, the
  outer side retrograde-rich) can fake a mid-zone step in a resonance-bounded zone. Pre-registered
  test: does an edge-sorting model plus a family step beat edge sorting alone? Parametric bootstrap,
  200 replicas:
  - CYBELE: dlnL = 12.6 (null 95% 6.9), p < 0.005; a_c 3.418 (68% 3.370–3.430), K_f 0.73.
  - INNER_DARK: dlnL = 10.1, p = 0.01. The best a_c is **2.474**, not 2.366. The profile has two maxima:
    2.366 (dlnL 8.1, Delbo) and 2.474 (10.1). The 3:1 edge layer may be under-modelled.
  - INNER_BRIGHT (control): dlnL 30.5, p < 0.005 (Flora/Vesta/Nysa halos among "non-family" bodies).
    So "step beyond edge sorting" is common and is not by itself a family.
- **Delbo after the edge test:** a step at Delbo's 2.366 still beats edge sorting alone, but the
  location is no longer unique (2.474 is comparable). Downgraded from "pinned at 2.358" to "a step near
  2.36 survives edge sorting; a second step near 2.47 competes".
- **Cybele anomaly** (exploratory splits): non-family bodies are retrograde 72–76% at a < 3.40 and
  prograde (retrograde 10–20%) at a > 3.43.
  - Holds in Ďurech-only and DR4-only poles, at low and high i, at small and large D.
  - Strongest for D ≥ 15 km (22/24 vs 2/12). For those sizes a single Yarkovsky source at 3.42 cannot
    spread bodies 0.07–0.12 au in 4.5 Gyr (K ≲ 1.3 au km for ρ = 2.5).
  - Ďurech & Hanuš 2023 note a prograde/retrograde asymmetry "to a lesser extent" in Cybeles and
    discuss secular spin-orbit resonances.
  - **Status: an unexplained, robust spin-sense dichotomy, not a family claim.** Candidates: a very
    old, low-density dispersed family; spin-orbit resonance capture; something else.

## 2026-12-20 — Cybele spin anomaly follow-up (`src/cybele_anomaly.py`, `src/cybele_forward.py`; predictions stated in the docstrings first)
- **Correction to 2026-12-19:** the claim "too wide for Yarkovsky" assumed ρ = 2.5. Cybele bodies have
  ρ ≈ 1.3, for which 4.5 Gyr of full drift moves a 15 km body 0.17 au, more than half the 2:1–7:4
  zone. The earlier edge model's 8-step K grid also could not place its split near 3.41. Both fixed.
- **Diagnostics:**
  - Spin-orbit-resonance hypothesis not supported: no low-|β| excess inward (4% against 2%).
  - Composition identical across the step (pV KS p = 0.96; same Gaia class mix). This is a weak test
    in an all-dark zone.
  - No number-density dip at the midpoint.
  - The step lies at 3.39–3.42 for every D bin.
- **Fine-grid edge model:** edge + family still beats free edge sorting (dlnL 8.7, bootstrap p = 0.01).
  **The best "family" a_c = 3.428 = the zone midpoint (3.429)**, which is where saturated edge sorting
  would put a step. This motivated the forward model.
- **Physical forward model:** uniform start; drift at measured tilts with v ∝ 1/(ρD); YORP sense
  reversals τ0 (D/10)²; removal at 3.278 and 3.579; a 60-point grid over ρ, τ0 and T.
  - Best lnL −99.7 (ρ 1.3, no reversals, T 2 Gyr), against edge + family −77.1 and constant-p −111.6.
  - Pre-stated rule: worse by more than 6 → **the anomaly stands; edge sorting does not explain it.**
  - Failure mode: the model gives a smooth gradient and a 50/50 middle for D ≥ 20 km. The data show
    a sharp step at all sizes (D 25–100: 7/8 retrograde at a < 3.39, 1/5 at a > 3.44; small numbers).
- **Status:** a robust spin-sense step at 3.41–3.43 in non-family Cybele bodies.
  - Not explained by edge sorting, catalogue systematics, or (by test S1) spin-orbit resonances.
  - Unexplained candidates: (1) an old dark family centred ~3.42 that is not visible as a V-shape
    (CYB_dark V-scan null); (2) dynamics the 1-D model omits (resonances inside the zone, the chaotic
    2:1 border, secular resonances); (3) a non-Yarkovsky spin-sense/position correlation for large
    bodies (e.g. a collisional ejection field).
  - The coincidence with the zone midpoint is notable and argues for a dynamical cause.
  - **Not claimed as a family.** Next decisive step: an N-body + Yarkovsky test with the real
    resonance structure (REBOUND), or more spins.

## 2026-12-20 (late) — Cybele N-body test (`src/cybele_nbody.py`, REBOUND 4.4.10 + REBOUNDx 4.4.1)
- Setup: Sun, Jupiter and Saturn; 800 test particles at 3.20–3.70 au; accelerated Yarkovsky drift via
  `modify_orbits_forces`. FAST run 20 Myr; SLOW run 60 Myr (drift ×1/3).
- Deviation (recorded before results): dt = 0.5 yr and particles split into 8 chunks.
- Install note: rebound 5.2.5's wheel fails under this x86_64 (Rosetta) Python (missing whfast512
  symbol), so rebound is pinned to 4.4.10.
- **Pre-registered verdict: ANOMALY STANDS.** Best lnL −101.5 (SLOW) and −103.0 (FAST) with per-body
  drift d_i ∝ |sin β|/(ρD), against −77.1 for the step model.
- **But the N-body runs reproduce the step location and sense.** At nominal drift ≈ 0.08–0.15 au the
  survivors' retrograde share goes from ~1.0 at 3.31–3.37 to 0.86 at 3.40, 0.30 at 3.43 and 0 beyond.
  This is a sharp retrograde→prograde step at ~3.42, as observed. It is the midpoint between the
  *effective* edges (the chaotic 2:1 border ~3.31 and ~3.55), not between the nominal resonance
  centres.
- Survivor density occupies 3.32–3.56, like the real non-family population.
- Exploratory fit: one drift d for all bodies plus a contamination fraction f.
  - Best lnL −87.9 (SLOW: d = 0.05, f = 0.2) and −90.9 (FAST).
  - Still 10.8 below the step model; AIC prefers the step model by 7.6.
  - SLOW beats FAST at every d, so the 100–1000× acceleration probably blunts the sorting.
- **Reading:** the Cybele spin step is most likely resonance-edge sorting in the real resonance
  geometry. Its location (~3.42 au, the effective-zone midpoint) and sense are reproduced. Two things
  are not yet reproduced: the sharpness at small drift, and the step in the largest bodies (which
  barely drift). Contamination and YORP physics are crude, and the acceleration matters.
- **Status: downgraded from "anomaly" to "probably dynamical (edge sorting); residual tension".** Not
  a family candidate.
- A decisive run needs near-real drift speeds (≥ 10× longer), more particles near 3.35–3.50 and YORP
  sense reversals.

## 2026-12-21 — blind spin-step scan rerun with a resonance-edge-sorting null (`src/spin_scan_edge.py`, pre-registered)
- Each zone between resonances is fitted with a free edge-sorting model. A step must beat that model
  (parametric bootstrap, 100 replicas). Combined spins, non-family, sin i < 0.3, dark and bright.
- **MAJOR edges** (ν6, 3:1, 5:2, 7:3, 2:1):
  - 36 steps with p < 0.05: 13 unattributed against 13.3 expected by chance (p = 0.57); halos 21
    against 19.1.
  - **No new family.**
- **ALL edges** (adding 7:2, 10:3, 8:3, 9:4, 11:5): 8 unattributed against 9.1 expected (p = 0.69).
  **No new family.**
- **Delbo verdict (pre-registered rule): WEAKENED.**
  - ALL edges: a dark step at 2.359 (dlnL 10.1, p < 0.01).
  - MAJOR edges: the profile at 2.367 has dlnL 8.8 against a null 95% of 8.53, so p ≈ 0.05, just
    failing. The 7:2-adjacent step at 2.275 and the 3:1-side step at 2.475 compete.
- **Erigone check** (`src/erigone_check.py`, exploratory; this label was present in the earlier
  attributions too and I had under-weighted it).
  - Erigone is a young dark family with its vertex at 2.369 and K = 0.094. The dark step's label is
    halo:Erigone.
  - Inward-leg retrograde share: 0.77 (82/107) within 3 K_Erigone. Beyond that it is 0.69 (73/106,
    p = 6e-5), out to 18 K_Erigone (u ≤ 1.69).
  - A young family's halo cannot reach that far, so Erigone explains at most the inner part.
- **Net Delbo status:**
  - Supported by spin sense outside Erigone's reach (p = 6e-5) and by the targeted void.
  - The spin-step *location* is not unique once edge sorting is modelled. With major edges only it
    is borderline (p ≈ 0.05).
  - **Stated as "supported, with caveats", not "confirmed".**

## 2026-12-21 — idea 5: joint V-shape + spin-step detector (`src/joint_detector.py`, pre-registered) — NULL
- Fisher combination of local permutation p-values (100 size permutations for the V term, 100 spin-sign
  permutations for the spin term). Same samples as run_scan. Injected families carry simulated spins
  (inward 66% retrograde, outward 34%, at the sample's spin fraction).
- Pre-registered usefulness rule (4 Gyr, N = 60, belt average): joint excess efficiency +0.07 against
  the best single term +0.07 (V-shape alone). **NOT useful.** Other cells: N = 120, 4 Gyr: X +0.09,
  XV +0.09, XS +0.01. The spin term alone is ~0 because spin fractions are ~30% and the injected
  contrast is only 0.66/0.34.
- Stage A: the joint statistic recovers 0.29 of 308 census families against 0.25 at shifted
  positions (V alone 0.38/0.34; spin alone 0.37/0.36). No discrimination.
- Stage B: 65 "significant" joint peaks, but the statistic is **saturated**. Most cells reach the
  ceiling X = 18.46 (= 2 × 2 ln 101), because real belt structure beats every permutation. The same
  lesson as the C1 size-permutation threshold. **The peaks are not interpreted** (logged in
  `results/joint_candidates.csv` for the record only).
- Lesson: combining two permutation-null statistics does not escape the structured-background
  problem. A useful joint detector would need structured nulls (contrast criterion or an edge-sorting
  spin null) for both terms, and many more spins per body. Not pursued further now.

## 2026-12-21 — idea 6: map-level forward model of ghost families (`src/forward_ghosts.py`, pre-registered)
- Simplified from the planned hierarchical deconvolution. Whole-map statistic T = standardised (mean
  max-V z) + (mean positive spin-step dlnL) for the real stage-B samples, compared with simulated
  ghost-free belts plus k planted 2.5–4.5 Gyr families.
  - Ghost-free belts: sizes permuted; spins drawn from the fitted edge-sorting model.
  - Planted families carry sizes and spins.
  - 40 simulations per (k, n); k ∈ {0, 1, 2, 3, 5, 8}, n ∈ {60, 120}.
- **Validation passed:** 3-ghost mocks give UL ≥ 3 in 91% (needed 80%); ghost-free mocks give
  UL ≤ 2 in 66% (needed 50%).
- **Real data have more structure than the ghost-free model in 12 of 14 samples** (p_excess < 0.05).
  This comes from known-family halos and unmodelled dynamics (or ghosts), and it loosens the limits.
- **90% upper limits on 2.5–4.5 Gyr ghost families** (members with D ≥ Dmin):
  - pristine zone: dark lo < 3 (n = 120) and < 8 (n = 60); dark hi < 2 and < 5; bright hi < 2 and < 5;
    bright lo < 8 (n = 120).
  - dark middle hi < 8 (n = 120); bright outer hi < 8 (n = 120).
  - Inner belt (dark and bright), middle lo, and outer lo and dark outer hi: unconstrained (> 8).
- The earlier candidate-counting limits (`limits_B.csv`) gave no 4 Gyr limit in any of these
  albedo-split samples. **The forward model adds the first constraints there (6 of 14 samples).**
- Q2 reading: the dynamically quiet pristine zone (2.82–2.96) can hide at most ~2–3 large (120-member)
  ancient families per slab. Elsewhere, known-family halos and resonance structure dominate the maps,
  and the current data cannot count ghost families.

## 2026-12-22 — idea 7 pilot: SPHEREx DR1 spectrophotometry of asteroids (`src/spherex_asteroid.py`)
- Method: Horizons ephemeris → SPHEREx DR1 exposures near quadrature (IRSA TAP) → streamed cutouts →
  ePSF forced photometry along the track (photometry core adapted from the author's
  cold_neighbours_tdwarfs `spherex_sed.py`). No cutouts stored; outputs are CSVs in `results/spherex/`.
- **Pointing systematic:** predicted positions are offset by (dx, dy) ≈ (−0.05, −0.25) px
  (≈ 1.5″), consistently across 51, 24, 10 and 142. The PSF is badly undersampled (σ ≈ 0.45 px),
  so fixed-position photometry was 29% low with 30% scatter. A free centroid cuts the scatter to 9%.
  The final code searches ±0.4 px around the systematic offset; the ±1.2 px version locked onto
  neighbours for faint targets. Kept for comparison: `51_fixedpos.csv`, `2322_wideoffset.csv`.
- **Results** (one DR1 year; 0.75–5 µm):
  - **(51) Nemausa** (Ch, V 12.5): clear 3-µm band, R ≈ 0.55–0.75 at 2.8–3.0 µm against 1.3 continuum.
  - (24) Themis and (10) Hygiea: shallow or flat in the 2.85–3.05 µm window (depth ≈ 0.07–0.12);
    the window is sparsely sampled (5–7 points) and the thermal tail starts near 3.3 µm.
  - (142) Polana (V 14.8): clean photometry (flux matches V, χ²ᵣ ≈ 2), but only 40 of 163 exposures
    usable and none in the band.
  - (25) Phocaea (S, negative control): 57 of 364 usable; scattered; inconclusive.
  - **(2322), a 15 km Delbo-leg body (V 17.9): fails.** Field stars confuse the 6″ pixels (negative
    fluxes, χ²ᵣ ≈ 340).
- **Verdict:**
  - Single-object 3-µm work is feasible for bright dark asteroids (V ≲ 13; Nemausa works).
  - It is marginal at V ≈ 15 (sparse band coverage, low usable fraction).
  - It is **not feasible at V ≈ 18**, the ghost-family member regime, without star subtraction
    (static-sky templates from other SPHEREx visits) plus a thermal (NEATM) correction and stacking
    of members. That is a project in itself, as IDEAS.md anticipated. PARKED.

## 2026-12-22 — idea 7b pre-registered: SPHEREx 3-µm hydration of 431 dark D ≥ 50 km asteroids (`src/spherex_bigbodies.py`)
- Tests fixed before any big-body photometry:
  - **V (validation):** SPHEREx 3-µm depth vs the Gaia DR4 0.7-µm band (must pass before anything is
    interpreted).
  - **S1:** hydrated fraction by zone.
  - **S2:** Delbo-leg bodies.
  - **S3 (exploratory):** prograde vs retrograde for D ≥ 100 km.
- The 0.7-µm metric checks out: Ch types 51, 13, 19 give 0.031–0.035; Ceres, Pallas, Hygiea and Themis
  give ≈ 0.
- Photometry batch launched 2026-12-22 23:12: 3 workers, resumable (a CSV per body is the ledger),
  `logs/spherex_big.log`. The pilot CSVs were renamed *_pilot.csv so every body runs through the same code.
- 2026-12-23 amendment, made before any big-body photometry was analysed (requested via the
  coordinating session on the user's behalf):
  - Control test C added: 40 largest S types as negatives (Pallas excluded as a misclassified B type);
    Nemausa, Egeria and Fortuna as positives.
  - The exploratory S3 is replaced by pre-registered hypothesis H3: no hydration difference by spin sense
    at D ≥ 100 km, with a D 50–100 km control and a permutation null.
  - Usable-image yield is reported per object.
  - Controls batch launched (PID 98905). CLAUDE.md is unchanged: phase details are in PLAN.md §9d and
    STATUS.md.
- 2026-12-23: the first batch stalled for 10 h at 27 bodies (a hung connection inside the thread pool).
  Fixes:
  - each body now runs in its own subprocess with a 30-min hard limit, and timed-out bodies are retried
    once;
  - the per-day TAP queries (6–20 s each under IRSA load) are replaced by one query per ≤ 4-day block
    plus a local footprint test. On Nemausa this finds all exposures the pilot used, plus 6 more, in 69 s
    instead of ~11 min.
  - Relaunched with 4 + 1 workers; ~3.6 min per body overall, so about a day for the full sample.
  - Usable-image yield is low for many bodies (e.g. 423: 36 of 447; 259: 5 of 142); it will be reported.

## 2026-12-23 21:40 — SPHEREx batch: import-race fix
17 targets failed with AttributeError (matplotlib partially initialised; lazy import of matplotlib.path inside threaded _inside()). Moved import to module top; failed targets rerun after main batch (done = CSV exists).

## 2026-12-24 — SPHEREx survey: DR1-only by accident; declared DR1 primary
Batch finished 07:22 (431/431, 41/41). Before running tests, found that 176 bodies had <80% of candidate exposures
processed. Cause: l2path built a DR1 datalink ID, which returns an empty table for exposures in spherex_qr3
(obscore holds dr1, dr1_deep, qr3, qr3_deep). E.g. (46): 2 DR1 + 161 QR3 candidates -> 2 rows; (10): 239 DR1 -> 235 rows.
So DR1 photometry is complete. Fix: use obscore access_url; new SPHEREX_COLLS/SPHEREX_SUFFIX env options.
Declared (PLAN 9d) before any statistic: DR1 primary; QR3 a labelled post-hoc supplement.
Also: 16 blank CSVs (all candidates QR3, zero rows written) set aside as *.blank and rerun on DR1, plus (51) Nemausa,
which was missing (its catalogue pV puts it outside the target cut but it is a pre-registered positive control).
Report fixes: float target numbers in filenames; empty files. run() now raises if < 50% of exposures process.

## 2026-12-24 — 7b verdict: controls FAILED (pre-registered), honest null
results/spherex_bigbodies.txt: 417/431 with output, 118 measurable. V PASS (rho +0.36, p 2.6e-5; Fisher 0.0013).
C FAIL: S-type negatives 5/13 hydrated (0.38 > 0.15), median depth 0.105; positives 51 0.49±0.09 hydrated, 13 & 19
not measurable (DR1: 13 has 1 point in 2.75-3.0 um). Diagnosis (post hoc): S-type median R drops 1.355 -> 1.12 between
2.3-2.4 and 2.4-2.5 um = detector 3/4 boundary inside the 2.2-2.6 continuum window. Pre-registered H3 numbers (not
interpretable): D>=100 prograde 9/11 vs retro 2/10 (p 0.009); control 50-100 km no difference.
Post hoc detector-4 continuum (2.42-2.65): negatives 1/10 (pass), positives still unmeasurable -> C FAIL;
H3 7/10 vs 1/7, Fisher 0.050, perm 0.039; retrogrades concentrated at a > 3.1 au (zone confound). Not claimed.
Yield: median 161 DR1 exposures processed per body, 47 usable (0.32), median 2 points in 2.75-3.0 um.

## 2026-12-24 — 7c QR3 supplement pre-registered (PLAN §9e) before any QR3 photometry
Detector-4 continuum 2.42-2.65, per-release normalisation, release-agreement check, QR3-alone = independent H3 replication.

## 2026-12-25 — 7c verdict (PLAN §9e): controls FAILED again; H3 not replicable
QR3 batch: 430/431 (stopped once at session teardown, relaunched; 2 disk-full failures at 15:00 from outside the
project, retried). Release check ok (QR3/DR1 1.037 at 1.9-2.4 um, 1.024 at 2.42-2.65 um; 15/12 bodies).
QR3 alone: 25 measurable; V rho +0.19 p 0.18 FAIL; negatives 0/2; positives none measurable -> C FAIL; H3 N=5.
Pooled: 130 measurable; V rho +0.42 p 2.7e-7 PASS; negatives 1/13 (0.08) ok; 51 0.45±0.10 hydrated, 13 & 19 not
measurable -> C FAIL. H3 pooled D>=100 8/13 vs 1/10 (Fisher 0.029), control none: by §9e not a finding (needs
QR3-alone replication, which the data cannot provide). Yield label in the report now names the release(s).

## 2026-12-25 — 7d Gaia-band07 H3 test pre-registered (PLAN §9f) before computing the comparison

## 2026-12-25 — 7d verdict: Gaia 0.7-um H3 test null
results/gaia_h3.txt. Primary (dark D>=100, 22 seen bodies excluded): N 46 (26 pro/20 retro), median band07 diff
+0.0009, zone-stratified perm p 0.843, MW 0.528. Controls: dark 50-100 p 0.961 (N 178); bright D>=50 p 0.082 (N 48).
Exploratory: all D>=100 incl. seen diff +0.0044 p 0.19 (the hint is carried by seen bodies); 20-50 and 10-20 km flat.
Post-hoc power: 60% vs 10% with +0.03 detected 266/300 = 0.89. H3 no-difference prediction stands; idea 7 closed.

## 2026-12-25 — C5 mock belts pre-registered (PLAN §9g)

## 2026-12-25 — C5 verdict (PLAN §9g)
Pre-registered (sharp Vs, conc 0.35, no K scatter): power >= 0.8 in 13-14/14 samples per variant; born big
disfavoured (P(T_BB <= T_real) <= 0.10) in 7-10/14: bright inner/middle(hi,lo), dark inner/middle(hi,lo),
dark pristine(hi,lo), plus bright_outer_hi or bright_pristine_hi in some variants; never dark/bright outer_lo,
dark_outer_hi. Post hoc --blur (conc 1, lognormal K sigma 0.5): median T_BB ~ -4..+4, power 0/14 in every variant.
Conclusion: Q1 via V statistics is limited by unknown V sharpness at 4 Gyr; not a born-small result.
- 2026-12-25: Pre-registered V-blurring calibration (PLAN §9h): YORP-cycle ageing model, empirical check on 18 old families picks tau0, C5 rerun with physical Vs.
- 2026-12-25: §9h done. Ageing table (results/v_blur/table.npz, regenerable, not committed). Old-family check: data median y 0.355; models tau0 5/15/50: 0.567/0.736/0.670 -> chosen tau0 = 5 (no model matches; all too sharp). C5 phys5: mixed (disc 5-8/14; disfavoured 1,1,1,0,0,5); phys5+diff similar (1,1,1,0,0,4); phys15: 5-8 disfavoured; phys50: 6-10. Verdict: mixed, tau0-dependent; the data-preferred end is the weak end. Note: first --diff launch failed (zsh did not split args), rerun separately.
- 2026-12-25: Pre-registered §9i: membership-selection model (ejection core, interlopers, a-window truncation) for the tau0 calibration; tau0 grid adds 2 Myr.
- 2026-12-25: §9i done (results/v_blur_sel.txt). Selection model: all tau0 fit (dev 0.039 (50), 0.040 (15), 0.047 (5), 0.041 (2)); chosen 50 by rule. C5 phys50_core: disfavoured 8,9,8,8,6,9 -> pre-registered verdict 'born big disfavoured given ageing model'. Post-hoc phys5_core: 1,1,1,0,0,5; phys2_core: 0 everywhere. Honest headline: Q1 depends on tau0, which old families cannot pin. Fixed a dropped TAG default in c5_mock_belts.py before running.
- 2026-12-25: Pre-registered §9j: tau0 from the 12 reliable YORP detections (Durech et al. 2024 Table 1).
- 2026-12-25: §9j done. tau0 (P0 6 h) median 8.0 Myr (bootstrap 68% 4.9-18.9), range 1.8-87; P0 4 h: 12.0; 10 h: 4.8. C5 +core: yorp6h (primary) disfavoured 0,0,1,0,1,3 -> MIXED; phys8 3,4,3,5,6,4 (dark only); yorp4h 4,5,4,2,2,4; yorp10h all 0. Verdict: mixed; born big not excluded with realistic YORP diversity.
- 2026-12-25: First full paper draft (paper/ancient_families_paper.tex, 10 pp; new fig results/fig_vblur.png via src/figures.py vblur). Refs marked with a dagger are recalled, to verify.
- 2026-12-25: Paper references verified (Hanus 2011, Vokrouhlicky 2006, Morbidelli 2009 Icarus 204 558, Carruba 2016 MNRAS 458 3731); daggers removed.
- 2026-12-25: PSJ/AASTeX v7 version compiled (paper/ancient_families_psj.pdf, 8 pp two-column) with AASTeX 7.0.1 downloaded from CTAN into paper/aastex/ (git-ignored). Build: TEXINPUTS=./aastex/aastex//: BSTINPUTS=./aastex/aastex//: latexmk -pdf ancient_families_psj.tex. To fill: affiliation, email, UAT keyword IDs.
