# PLAN — belt-wide, composition-split search for ancient ("ghost") asteroid families

Status: **approved by the user 2026-12-19. M0 and M1 done; M2 in progress** (see LOG for results).
Literature and gap analysis: `docs/LITERATURE.md`. Feasibility result: §9 and `results/feasibility/`.

## 1. Questions and what would answer them

**Q1. Born big or born small?** The test uses the size-frequency distribution (SFD) of bodies that sit
outside every family V, the candidate surviving planetesimals. Delbo 2017 and Ferrone 2023 did this for
the inner belt only; we extend it to every region and composition class.
- *Born big* (streaming instability; Morbidelli 2009; Klahr & Schreiber 2020) predicts:
  - very few non-family bodies below D ~ 30–50 km once ghost families are removed;
  - a steep surviving SFD above ~100 km and a shallow one below;
  - the same characteristic size in every region and class.
- *Born small* (accretion from km-sized bodies) predicts:
  - a substantial non-family population down to D ~ 10 km that no V-shape can absorb;
  - an SFD continuous across 10–100 km with no characteristic size;
  - the same picture in every class.
- The discriminating number is the **"planetesimal fraction"**: the fraction of D = 10–35 km bodies of
  each class that lie outside every V after the search, as a function of D. We compare it with the same
  number for injected born-big and born-small synthetic belts that have gone through the same pipeline
  (§6).

**Q2. How many ancient families survive, and how old are they?** Measured by:
- the number of families with V age > 2, > 3 and > 4 Gyr, per class and region, corrected for
  completeness with the injection grid;
- the age distribution of those families.
- Interpretation:
  - *Many* ≥ 4 Gyr families everywhere → the belt kept most of its early mass long enough to suffer
    frequent large breakups. This argues against fast, strong early depletion (or for depletion that
    happened after the breakups).
  - *Few or none* outside the inner belt, with tight upper limits → consistent with strong early
    depletion and dynamical erasure (e.g. during the giant-planet instability, which spreads e and i but
    preserves a–D V's only partly).
- A clean, completeness-calibrated **upper limit** on the number of ancient families per class and
  region is a publishable result in itself (§10).

## 2. Data (all public, streamed, lean; total < 1 GB)

| Dataset | Content | Size / access | Status |
|---|---|---|---|
| **Nesvorný et al. 2024 proper elements** (Proper25 distribution) | a, e, sin i, g, s, H for **1,249,051** asteroids | 133 MB; `www2.boulder.swri.edu/~davidn/Proper25/` (needs system curl: incomplete TLS chain) | downloaded |
| **Nesvorný 2026 census** | 335 families: membership, taxonomy, albedo, **C₀**, age | 335 files (~30 MB) + list | downloaded |
| AstDyS synthetic proper elements + family table (`all.famrec`) | ~1.4 M objects; independent proper elements and family IDs | 104 MB; `newton.spacedys.com/~astdys2/propsynth/` | downloaded (cross-check) |
| **JPL SBDB diameters/albedos** (NEOWISE-dominated: Mainzer/Masiero/Nugent) | D, pV, σD for 135,476 numbered asteroids | 8 MB; `ssd-api.jpl.nasa.gov/sbdb_query.api` | downloaded |
| **Gaia DR4 SSO** (Dec 2026) | mean reflectance spectra (16 bands, 360–1010 nm) for **100,648** objects; 33-class probabilistic taxonomy | ~60 + ~80 MB; ESA Gaia TAP, chunked (50k row cap) | fetching |
| Gaia DR3 SSO spectra | 60,518 objects; consistency check of DR4 colours | ~70 MB; same TAP | optional |
| SDSS MOC4 colours | ~100k objects (a*, i−z) | ~100 MB; **PDS SBN is behind a Cloudflare browser check → user hand-download** (optional) | not fetched |
| MOVIS (VISTA NIR colours) | ~40k objects, Y−J, J−Ks (helps the S/V/A split, olivine) | CDS VizieR J/A+A/617/A12 | VizieR TAP timed out today; retry later (optional) |

The raw NEOWISE PDS release (Mainzer et al. 2019) is also behind the Cloudflare check. SBDB carries
these values with provenance, so it is the working substitute. Joined with the proper elements:
**125,713** objects have D and pV.

## 3. Composition classes

The aim is a small number of robust classes, not detailed taxonomy. Each object gets a class
probability vector and a hard label used in the scan.

| Class | Criteria (first pass; tuned on members of known families with catalogued taxonomy) |
|---|---|
| **C-complex / dark** (C, B, Cb, Ch) | pV < 0.10 and Gaia spectral slope low/neutral; B = negative slope |
| **P/D/T (dark-red)** | pV < 0.10 and steep red Gaia slope (Bhat et al. 2025) |
| **X (moderate albedo, M/E)** | 0.10 < pV < 0.30, flat-to-red slope, no 1-µm band |
| **S-complex** | pV > 0.12 and 1-µm band (Gaia 750/900–1010 nm ratio) plus a red visible slope |
| **V-type** | deep 1-µm band (z−i-like Gaia index) and pV > 0.25 |
| **L/K** | moderate albedo, L-type Gaia slope/curvature (Balossi et al. 2024) |

- **Tier A:** WISE albedo plus Gaia DR4 spectrum (about 50–70k objects, D ≳ 3–5 km).
- **Tier B:** WISE albedo only (about 125k objects). Three albedo classes: dark < 0.10, intermediate
  0.10–0.20, bright > 0.20, with a log-pV double-Gaussian split per region as in Ferrone 2023.
- **Tier C:** all 1.25M objects from H only, without composition. This is the classic search, used as
  a context and completeness baseline. D comes from H plus the regional mean albedo.
- Misclassification enters the injections: injected members get class labels drawn from the measured
  confusion matrix of known-family members.

## 4. The V-shape matched filter (implemented: `src/vshape.py`)

**Geometry.** A family with vertex a_c and envelope K (in au km) fills |a − a_c| ≤ K/D. Define
u = |a − a_c|·D; members then have u ≤ K. In Nesvorný's convention, K = C·1329/√pV.

**Statistic.** For each trial (a_c, K, w, side) count objects in the inner band K(1−w) < u ≤ K and the
outer band K < u ≤ K(1+w), within a window |a − a_c| ≤ Δa_max (one side or both).
- Under the null, N_in given N_in + N_out is binomial.
- The null probability p₀ comes from the **exact size-permutation expectation**. It is computed
  analytically from the empirical D distribution and the |Δa| histogram of the window, with no Monte
  Carlo.
- z is the Gaussian equivalent of the exact binomial tail probability. An anti-V z (the lower tail) is
  also returned as a control.

**Grid**
- a_c: 2.10–3.30 au in steps of 0.002 au.
- K: 0.02–3 au km, 70 log steps. K is the age clock: age ≈ K / (da/dt at 1 km). The calibration is
  *our own*, against the census families with known ages, per class and region (feasibility shows our
  K is about 1.3–2.4× Nesvorný's C₀-derived value, so a convention offset must be calibrated, not
  assumed).
- w ∈ {0.25, 0.40}. w = 0.25 missed Erigone; w = 0.40 recovered it.
- side ∈ {left, right, both}. Resonances truncate many families on one side.
- Δa_max is scaled with K so the border stays inside the window down to D_min.

**Scan units.** Run separately for each class × region:
- regions are inner (2.15–2.50), middle (2.50–2.82), pristine (2.82–2.96) and outer (2.96–3.30);
- each region is split into low and high inclination, at sin i = 0.30 in the inner belt (Hungaria and
  Phocaea are excluded) and at sin i ≈ 0.20 elsewhere;
- Cybele and Hilda are an optional extension.

**Peak finding**
- Non-maximum suppression in (a_c, log K).
- **Ridge rejection.** Feasibility showed long diagonal ridges in (a_c, K) produced by large-scale
  size gradients. A detection must be localised: its z must drop by a set amount within ±0.03 au in
  a_c at fixed K/a_c ratio.
- **Two-leg or vertex-density check.** A real family should also show interior over-density near the
  vertex, or two legs where no resonance cuts one off.

**Known-family removal (stage B).** Following Delbo/Ferrone, remove every object inside the V envelope
of each census family. Using catalogue HCM membership alone is not enough: feasibility left the
Nysa-Polana halo in place and re-detected it. Each family is first refitted with our filter on its own
members.

## 5. Observational completeness in D

- **WISE selection.** Detection depends on D, pV and heliocentric distance, so the D-completeness limit
  rises outward. The limit is about 2 km for dark inner-belt objects and about 5–8 km for bright
  outer-belt ones.
- **Measuring it.** The selection function is estimated empirically as
  S(H, a, class) = N(with WISE D) / N(proper-element catalogue) in bins, where H is complete to about
  17–18 across the belt. The Gaia DR4 spectrum selection (G ≲ 20.5, so in practice D ≳ 3–5 km) is
  handled the same way.
- **How it is used**
  1. Per region and class, set a D_min where S > 0.8, and scan only above it.
  2. The permutation null preserves the D distribution, so smooth incompleteness in D alone cannot make
     a border. What could bias the statistic is incompleteness that depends on *a* at fixed D. That
     part is tested by injecting families with the selection function applied (members dropped with
     probability 1 − S).
  3. Tier C (H-only, complete) serves as a cross-check, because any Tier A/B detection must also be
     visible there, diluted.

## 6. Controls and injections

**C1. Size shuffle within class and region.** This is implemented. Scanning catalogues with D permuted
gives the distribution of the global maximum z (look-elsewhere effect included). Feasibility: the 95%
quantile of the maximum is about 4.0–4.1 for 8k dark inner-belt objects.

**C2. a-axis mirror.**
- Reflecting a about the region centre (a → a_lo + a_hi − a) maps every V onto a V. A pure mirror is
  therefore *not* a null. Feasibility confirmed that its peaks map back exactly. We keep it only as a
  transposition and bookkeeping check.
- The useful mirror-type control is the **anti-V statistic**: a density that *rises* across the border.
  Families cannot make this; resonance and edge depletion can. Its excess over the shuffle null
  measures how much structured, non-family a–D signal a region has.
- Feasibility: the anti-V maximum is z = 7.9–10.7 against a shuffle 95% of 4.2–4.4. Such structure
  clearly exists.

**C3. Structured null (new; needed because of C2).**
- Shuffle D only among objects within a sliding Δa = 0.03–0.05 au. This keeps large-scale a–D gradients
  (resonance depletion, edge effects, the ridges) but destroys borders sharper than the bin.
- A second version is a smooth parametric model of n(a, D) fitted per region.
- Detections must beat the **structured-null** global-maximum distribution, not just C1.
- The real anti-V rate under C3 is the test that C3 is adequate.

**C4. Injection grid.**
- Synthetic families are added to the real catalogue, after known-family removal, with:
  - age, i.e. K, from 0.5 to 4.5 Gyr;
  - N(D > D_min) from 15 to 300;
  - SFD slope α from 1.5 to 3.5;
  - one or two legs;
  - border sharpness: concentration parameter, plus D-dependent scatter in K from YORP and
    initial-velocity spread;
  - class confusion and the selection function applied.
- About 50 random vertices per cell.
- Outputs: detection efficiency ε(age, N, α, class, region) and bias and scatter of the recovered age.
- These efficiencies convert observed counts into the intrinsic numbers and limits for Q2.

**C5. Synthetic whole belts for Q1.**
- Mock belts populated by (i) a born-big set (100 km planetesimals plus their families) and (ii) a
  born-small set (a continuous SFD to 1 km).
- Both are evolved kinematically with the same K-age law and passed through the full pipeline.
- The planetesimal-fraction curve in each mock is compared with the real one.

## 7. Validation (blind)

- **V1. Known families.** For every census family with at least 30 members in a class, does the
  stage-A blind scan return a peak within 0.02 au and ×1.6 in K of the member-only fit? Report the
  recovery rate against family size and age. The *same* scan code and thresholds as the ghost search are
  used.
  - Feasibility: Nysa-Polana was recovered at z = 13 (top peak) and Erigone at z = 6.3 (threshold 3.9).
  - Feasibility misses: Sulamitis (175 dark members, z = 1.4), Baptistina, Svea and Clarissa (small or
    young families, K below about 0.06).
- **V2. Published ancient families as blind targets.** They are *not* fed to the search; the scan is
  run first and the targets are looked up afterwards:
  - Delbo 2017 dark primordial (a_c ≈ 2.366, K ≈ 1.7 au km);
  - Ferrone 2023 S-type (a_c ≈ 2.369, K ≈ 1.4);
  - Delbo 2019 Athor and Zita (X-type);
  - Walsh 2013 new Polana;
  - Scania L-type (Avdellidou et al. 2025).
  - **Feasibility: the Delbo 2017 family was *not* recovered** (best z = 2.9–3.3 near the expected
    point, below threshold). Known-family removal still has to be done Delbo-style (V-envelope cuts)
    before this counts as a real miss. See §9.
- **V3. Age calibration.** Fit K against catalogued age for census families per class and region. This
  is checked against Yarkovsky theory: da/dt ∝ 1/(ρ D) and a function of obliquity and thermal inertia.

## 8. Compute, disk and parallel jobs

**Machine:** 10 cores and 16 GB RAM; about 21 GB of disk free.

**Cost per scan unit**
- About 1 s per 8k-object scan (166 a_c × 70 K × 3 sides).
- The cost grows with N in the window; belt-wide Tier B (125k objects) is about 1–3 min per class pass.

| Job | Units | Estimate |
|---|---|---|
| Stage A/B scans, Tiers A+B | ~6 classes × 8 region slabs × 2 w | < 1 h |
| C1 + C3 nulls (500 realisations each per unit) | ~100k scans | 1–3 days on 6 cores |
| C4 injection grid (~5 ages × 5 N × 3 α × 2 legs × 50 vertices × units) | ~200k scans | 1–2 weeks on 6 cores |
| C5 mock belts (2 scenarios × 50 realisations, full pipeline) | ~20k scans | 2–4 days |
| Tier C (1.25 M, H-only) baseline + 200 nulls | ~10 min/scan | ~2 days |

- **Disk:** data < 1 GB. Results are stored as compact per-unit `.npz` and `.parquet` files, under
  2 GB in total; z-maps for nulls are not kept, only their maxima and peak lists.
- **Jobs**
  - `src/run_scan.py` (to be written) takes a job list.
  - Each unit's output file is its ledger entry.
  - Writes are atomic.
  - Runs under `caffeinate -i` with a pool of 6 workers, leaving headroom for the sibling project.
  - Logs go to `logs/`.
  - Every job can be killed and restarted without loss.

## 9. Feasibility result (2026-12-19; `src/feasibility.py`, `results/feasibility/`)

**Sample:** dark (pV < 0.10) inner belt, 2.15–2.50 au, sin i < 0.30, WISE D of 2–100 km; N = 8,069
(2,359 of them catalogued family members).

**Stage A, all objects**
- Size-shuffle null: global maximum z has median 3.5 and 95% quantile 3.9.
- **Nysa-Polana** is recovered blind as the top peak: a_c = 2.486, K = 0.53, z = 13.3. Its
  member-only fit is a_c = 2.488, K = 0.57.
- **Erigone** is recovered at a_c = 2.370, K = 0.13, z = 6.3. Its member-only fit is 2.370 / 0.11 and
  its census age is 270 Myr.
- Not recovered: Sulamitis (z = 1.4) and the small young families.

**Stage B, catalogued members removed**
- The strongest signal is a *ridge*, not a localised peak: K ≈ 0.9–1.3 across a_c = 2.39–2.49,
  z ≈ 8–10. It is accompanied by significant anti-V signal: maximum z = 7.9 against a shuffle 95% of
  4.2.
- This is large-scale a–D structure in the dark background, either the Nysa-Polana halo or edge
  depletion. → C3 and ridge rejection are needed before any claim.

**Delbo 2017 dark primordial family:** not recovered (z ≈ 3). Possible reasons:
1. our known-family removal used HCM membership, not V envelopes;
2. a convention or conversion difference in K, to be checked against the paper;
3. genuinely low significance for our statistic.

**Injections:** 60-member, K = 1.7 dark families gave 1 of 12 recovered, because only about 30
members of D ≥ 5 km fall inside 2.15–2.50 au. Single-class, single-region sensitivity to ~4 Gyr dark
families is low with the current filter. Concentrating the statistic on the D ≳ 5 km border
(Delbo-like) is the first method task.

**Verdict.** The pipeline runs end to end on real data, is calibrated against shuffles, and recovers
known families blind. The main method risks are now concrete: structured background, ridges, and
sensitivity to the oldest families. They come before the belt-wide runs.

## 9b. M2 findings so far (2026-12-19; details in LOG)
- **Delbo 2017:** not a significant blind peak with either statistic. Its void is reproduced and becomes
  empty after Gaia DR4 removes 4 spectrally S-like "dark" interlopers: 0 against 6.3 expected,
  P = 0.001 a posteriori.
- **Ferrone 2023:** marginal, z ≈ 3.5.
- **Method change:** add a **blind void statistic**, i.e. a deficit of large bodies beyond one leg
  across the whole wedge, run on Gaia-cleaned classes and calibrated against permuted catalogues for
  the look-elsewhere effect. Narrow-lobe border tests stay for younger families.
- **Null scope:** local/jittered nulls test only features narrower than their width. They are not used
  to reject wide voids.

## 9c. Pre-registered stage-B criteria (fixed 2026-12-19 before stage-B results; `src/criteria.py`)
Stage A showed that the size-shuffle (C1) threshold is exceeded almost everywhere on real belt data.
So C1 is necessary but not sufficient.

**A V-shape counts as detected at (a_c, K) only if both hold:**
1. **Threshold.** Some config × side map exceeds that config's C1 95% global-max threshold within
   |Δa_c| < 0.02 au and |log K′/K| < 0.3.
2. **Contrast.** The box maximum z exceeds the 90th percentile of the same-K box maxima at every other
   vertex at least 0.04 au away in the same job.

**Applied identically to:**
- real stage-B NMS peaks (candidates);
- size-permuted catalogues, 20 per job (null candidate counts);
- injected families at their true positions (efficiency).

**Vetting columns, recorded but not used for selection:** the number of configs passing on their own,
the age, and the Gaia class mix in the interior lobe.

## 9d. Phase 7b — SPHEREx 3-µm hydration of large dark asteroids (pre-registered 2026-12-22, amended 2026-12-23 before analysis)
- Sample: 431 numbered bodies with pV < 0.10, D ≥ 50 km, 2.1–3.3 au (`ledger/spherex_targets.txt`).
- Controls (`ledger/spherex_controls.txt`):
  - negatives: the 40 largest S-class bodies, with (2) Pallas excluded;
  - positives: the Ch types (51) Nemausa, (13) Egeria and (19) Fortuna.
- Photometry: `src/spherex_asteroid.py` (forced ePSF fit along the Horizons track; pointing offset −0.25 px
  corrected). Resumable batch: one CSV per body is the ledger. Run under caffeinate; nothing large stored
  (~15 kB per body, about 7 MB in all).
- Tests, all fixed in the `src/spherex_bigbodies.py` docstring:
  - **V:** 3-µm depth vs the Gaia DR4 0.7-µm band.
  - **C:** S-type false-positive rate ≤ 0.15, and ≥ 2 of 3 positives hydrated.
  - **S1:** hydrated fraction by zone.
  - **S2:** Delbo leg.
  - **H3:** the D ≥ 100 km prograde lean (38/59, found post hoc) is pre-registered with the prediction
    *no hydration difference by spin sense*. Control: D = 50–100 km bodies plus a spin-label permutation
    null.
  - S1, S2 and H3 are interpreted only if V and C pass. The usable-image yield per object is reported.
- Known limits: 3–7 points in the band per body; thermal emission makes the depths lower bounds;
  bodies fainter than V ≈ 15 are sparse or confused.

- Data release (declared 2026-12-24, before any test statistic was computed): the primary analysis uses SPHEREx
  DR1 (`spherex_dr1`, MJD 60789.75–61174.49), the release the pilot validated. A bug skipped the quick-release
  exposures (`spherex_qr3`, MJD 61174.5–61367; the DR1-only datalink ID returns nothing for them), so the survey
  as run is DR1-only. QR3 is processed afterwards into `results/spherex/<n>_qr3.csv` and reported as a labelled
  post-hoc supplement (DR1+QR3), with a check that the 1.0–1.3 µm-normalised continua of the two releases agree.

## 9e. Phase 7c — SPHEREx QR3 supplement (pre-registered 2026-12-24, before any QR3 photometry)
The DR1 run (§9d) failed control C: a ~17% calibration step at the detector-3/4 boundary (2.42 µm) sat inside the
continuum window, and positives (13) and (19) had too few DR1 points. Everything below is fixed before QR3 data exist.
- Data: `spherex_qr3` + `spherex_qr3_deep` exposures (MJD 61174.5–61367) for the same 431 targets, the 40 S-type
  negatives and the positives 51, 13, 19, written to `results/spherex/<n>_qr3.csv`
  (`SPHEREX_COLLS=spherex_qr3,spherex_qr3_deep SPHEREX_SUFFIX=_qr3`). Photometry code unchanged except the
  access_url fix. Span extended to 2026-12-22 to cover QR3's end.
- Depth: band 2.75–3.00 µm; continuum **2.42–2.65 µm (detector 4 only)**. Each release is normalised separately
  by its own median R(1.0–1.3 µm) (≥ 3 points needed, else that release is dropped for that body), because the
  epochs differ in geometry and calibration. Then the points are pooled. Same chi2, point-count, flux-sanity and
  hydrated (depth ≥ 0.10 and > 2σ) definitions as §9d.
- Release check: for bodies with ≥ 3 points per release in 1.9–2.4 µm and 2.42–2.65 µm, the median ratio of the
  two releases' normalised R must be within 0.9–1.1; otherwise the pooled analysis is flagged as unreliable and
  QR3-alone is primary.
- Gates and tests as §9d (V, C, then S1, S2, H3 with its 50–100 km control and permutation null), evaluated on
  (i) pooled DR1+QR3 and (ii) QR3 alone. Because the DR1 H3 numbers have been seen, **QR3-alone is the independent
  replication of H3**; H3 counts as a finding only if V and C pass in QR3-alone and its D ≥ 100 km Fisher p < 0.05
  in the same direction (prograde more hydrated), absent in the control.
- Reported: usable points per body and per release, points in the band.

## 9f. Phase 7d — Gaia 0.7-µm version of H3 (pre-registered 2026-12-25, before the comparison was computed)
Question: do large dark prograde rotators show more aqueous alteration than retrograde ones? (SPHEREx hint, §9d/§9e:
D ≥ 100 km prograde 8/13 vs retrograde 1/10 "hydrated"; not replicable in SPHEREx.)
- Measure: Gaia DR4 0.7-µm band depth `band07` (definition in `src/spherex_bigbodies.py`, unchanged). It tracked the
  SPHEREx 3-µm depth (§9d test V, rho +0.36–0.45).
- Spins: `delbo_spin.load_spins()` (combined DR3/Lowell/ATLAS/Gaia DR4), requiring every solution to agree in sign
  and |β| ≥ 15°.
- Sample: numbered, pV < 0.10, 2.1 < a < 3.3 au, with both band07 and a spin.
- Already seen: band07 values of the 22 D ≥ 100 km bodies in the SPHEREx H3 tables (listed 2026-12-24). **Primary
  sample = D ≥ 100 km excluding those 22** (`ledger/gaia_h3_seen.txt`); all D ≥ 100 km reported as secondary.
- Primary statistic: difference in median band07, prograde − retrograde; p from 20,000 permutations of the spin
  labels **within the four zones of §9d** (removes the zone confound: retrogrades sit mostly beyond 3.1 au).
  Two-sided Mann-Whitney reported alongside.
- Finding (prograde more altered) only if all hold: primary zone-stratified p < 0.05 with prograde higher; no
  significant difference (p ≥ 0.05) in the dark D 50–100 km control; and no significant difference in the
  negative control of bright bodies (pV > 0.15, D ≥ 50 km), where band07 should be ~0 for both senses.
  Otherwise H3's "no difference" prediction stands for Gaia.
- Exploratory (not tested): the same difference in D 20–50 and 10–20 km bins; band07 of positives 13, 19, 51.

## 9g. C5 — born-big vs born-small mock belts (pre-registered 2026-12-25, before any mock was built)
Question: can the pipeline tell a belt whose non-family small bodies are ALL fragments of ancient families of big
parents (born big) from one where they are a primordial background (born small)?
- Samples, statistic T (T_V + T_S, standardised by the born-small sims) and spin model: exactly idea 6
  (`src/forward_ghosts.py`, the 14 stage-B samples).
- Born small (BS): idea 6's ghost-free belt: real a, sizes permuted, spins from the edge-sorting model.
- Born big (BB): every one of the sample's N bodies is replaced by a fragment of one of k ghost families with n
  in-sample members each (k = N / n rounded up; n ∈ {60, 120, 240}). Fragment sizes are the sample's real sizes
  permuted (same SFD as BS, so only the a–D structure differs). Family centres uniform in the region; members at
  |a − a_c| = (K/D)·U^0.35, as `vshape.inject_family`; members falling outside the region are discarded and
  redrawn. Spins as idea 6 (retrograde 0.66 inside a_c, 0.34 outside). Two age variants:
  BB-old 3.5–4.5 Gyr (all families from the early belt) and BB-wide 2.0–4.5 Gyr.
- 40 simulations per scenario per sample.
- Outputs per sample: power = P(T_BB > 90th percentile of T_BS); P(T_BB ≤ T_real) (BB excluded at 90% if
  ≤ 0.10) and P(T_BS ≥ T_real) (BS excluded if ≤ 0.10).
- Interpretation rules: a sample discriminates if power ≥ 0.8 for that BB variant. Born big is disfavoured for a
  sample only if it is excluded there AND the sample discriminates. Because 12/14 real samples already exceed the
  ghost-free model (idea 6: halos/unmodelled structure), an exclusion of BS is NOT evidence for born big; only
  the BB side is interpreted.

## 9h. V-blurring calibration — YORP-cycle ageing of synthetic families (pre-registered 2026-12-25, before any simulation)
Why: C5 (§9g) discriminates born big from born small only if 4-Gyr Vs stay sharp (edge-piled, one K per family);
with ad-hoc blur (uniform fill, ×/÷1.65 K scatter) it discriminates nowhere. This replaces the ad-hoc blur with
physics, checks it against real old families, and reruns C5.
Honest scope: a 1-D Monte Carlo of Yarkovsky drift with YORP spin cycles (the standard family-ageing approach),
plus major-resonance edges; NOT a 4-Gyr N-body integration (infeasible). Weak-resonance diffusion is a bracket.
- **A. Ageing model** (`src/v_blur.py`). Each fragment: da/dt = (K1/D)·cos γ(t), where K1/D is the maximum drift
  of the V convention used throughout (K = C_to_K(1e-4·age_Gyr·(2.5/a)², pV)), so |Δa| ≤ K/D by construction.
  YORP (averaged, Čapek–Vokrouhlický-type shape): dω/dt = s·(3cos²γ − 1)/(2τ_Y), dγ/dt = −sin(2γ)/(2ωτ_Y),
  with ω in units of the initial typical rate, s = ±1 at random per cycle, τ_Y = τ0·(D/1 km)²·(a/2.5 au)².
  Start: cos γ uniform in [−1, 1], ω log-uniform in [0.5, 2]. A cycle ends (new random cos γ, ω, s) when
  ω < 0.05 or ω > 10. Ejection: δa0 = 2a·V_t/v_orb, V_t ~ N(0, (30 m/s)·(5 km/D)/√3). Members drifting out
  of the sample region are redrawn (as §9g). Because the dynamics are self-similar, the model is tabulated once in
  θ = age/τ_Y (final x = Δa_Yark/(K/D) and final sign of cos γ).
  τ0 grid (YORP timescale of a 1-km body at 2.5 au): 5, 15, 50 Myr (bracketing literature values; centre 15).
  Diffusion variant: an extra Gaussian a-random walk with σ = 0.01 au at 4 Gyr (∝ √t). Primary: none.
- **B. Empirical check against real old families** (sets τ0). Families in the census with age ≥ 1 Gyr and
  ≥ 500 members (18 families: Eos, Vesta, Flora, Euphrosyne, Tirela, Themis, Eunomia, Hygiea, Koronis, Witt,
  Alauda, Welzenbach, Sylvia, Chloris, Ornamenta, Illyria, 1999 XT17, Pallas). Members with 3 ≤ D ≤ 20 km (WISE D, else H with the family pV). Vertex
  a_c and envelope K95 from `families.fit_vertex` in D space; y = |a − a_c|·D/K95. Statistic: the median of y over
  members with y ≤ 1 (0.79 for the old sharp model, U^0.35; 0.50 for uniform fill). The same statistic is
  computed for each family's mock (model at the family's catalogue age, a_c, pV and real member D's; envelope
  re-fitted the same way). Chosen τ0 = the grid value minimising the median |data − model| over the 18 families.
  Caveats stated in advance: HCM membership truncates wide wings and adds interlopers; several catalogue ages
  come from V slopes. So B decides τ0 only within the grid; it is not a measurement.
- **C. C5 rerun with physical Vs.** `src/c5_mock_belts.py --phys TAU0 [--diff]`: born-big members placed by
  model A (x and the spin sign from the final cos γ; retrograde = cos γ < 0), everything else exactly as §9g
  (same samples, BS sims, n ∈ {60, 120, 240}, BB-old and BB-wide, 40 sims, same verdict rules).
  Runs: chosen τ0 (primary), the other two τ0 (bracket), chosen τ0 + diffusion.
- **Verdict on Q1 via V statistics:** primary run: born big disfavoured in ≥ 3 samples (discriminating and
  P(T_BB ≤ T_real) ≤ 0.10) for ALL six BB variants → "born-big belts are disfavoured (given the ageing model)";
  discriminating in ≤ 2 samples in all variants → "V statistics cannot test Q1"; otherwise mixed, reported per
  variant. The bracket and diffusion runs are reported as robustness; a verdict that flips across them is
  stated as τ0-dependent.

## 9i. Membership-selection model for the V-blurring calibration (pre-registered 2026-12-25, before any run)
Why: in §9h real old families (median y 0.36) were more centrally concentrated than every ageing model (0.57–0.74),
so τ0 was chosen at the grid edge without any model fitting. Three biases were suspected: (1) HCM membership cuts
wide Yarkovsky wings; (2) interlopers; (3) a larger ejection core for big parents. This forward-models all three
in the mock families and re-chooses τ0.
- Mock family (per real family, 20 mocks per setting), built in `src/v_blur.py check_sel`:
  1. **Ejection core:** V_t ~ N(0, V_EJ·(5 km/D)/√3) with V_EJ = the parent's escape speed,
     v_esc = 1.18e-3 s⁻¹ × R_parent (ρ = 2.5 g/cm³), R_parent from the catalogue D_pb (100 km if missing);
     floor at 15 m/s.
  2. **Interlopers:** the real non-member bodies (no census family) with 3 ≤ D ≤ 20 km inside the family's
     a-window and its (e, sin i) box (catalogue envelope e0 ± 3·se, s0 ± 3·ss) are added as they are (real a, D).
     The model members are N_data − N_int (at least 30% of N_data), with D resampled from the real members.
  3. **Truncation:** model members outside the a-window [0.5th, 99.5th percentile of the real HCM members' a,
     all sizes] are dropped.
- Settings: τ0 ∈ {2, 5, 15, 50} Myr (2 added because 5 was at the grid edge) × interlopers on/off × core on/off.
  The primary setting is everything on. The others show which bias matters.
- Same statistic and choice rule as §9h (median of y ≤ 1; τ0 minimising the median |data − model| over the
  families), applied to the primary setting. Also reported: whether any τ0 brings the median deviation below 0.05
  ("the model fits" — otherwise the calibration is still not a fit).
- **C5 consequence:** if the newly chosen τ0 differs from 5 Myr, rerun C5 `--phys` with it plus the big-parent core
  (V_EJ = 118 m/s, a 100-km parent) and the same verdict rules as §9h. If it is 5 Myr, rerun only with the core
  added. Either way, this rerun is the updated primary C5 statement, and §9h's run becomes superseded (kept).

## 9j. τ0 from measured YORP spin accelerations (pre-registered 2026-12-25, before τ0 was computed)
Why: §9i showed old-family V profiles cannot pin τ0 (2–50 Myr fit equally), and the C5 verdict flips with τ0.
- Data: the 12 "highly reliable" YORP detections in Ďurech et al. 2024 (A&A 682, A93), Table 1: υ, P, D, ε
  (numbers only, stored in `data/yorp_detections.csv` with the reference). Orbits (a, e) from JPL SBDB.
  The two "possible, weak" cases are excluded.
- Mapping to the model: |dω/dt| = (ω0/τ_Y)·|3cos²ε − 1|/2, so τ_Y,i = ω0·|3cos²ε_i − 1| / (2|υ_i|), and
  τ0,i = τ_Y,i / [D_i² (a_i/2.5)² √(1 − e_i²)] (YORP ∝ 1/(D² a² √(1−e²)); density differences ignored).
  ω0 = 2π/P0 with P0 = 6 h (typical rotation of few-km main-belt asteroids); P0 = 4 and 10 h as brackets.
- Estimates: the median of τ0,i, with a bootstrap 68% interval.
- C5 runs (+ core, §9i), same verdict rules as §9h:
  primary = each fragment draws its own τ0 from the 12 empirical τ0,i (YORP efficiency really varies
  ~40× between bodies); secondary = the single median τ0; brackets = per-fragment draws at P0 = 4 and 10 h.
- Stated caveats: YORP detections favour strong YORP (small, fast, near-Earth bodies), which biases τ0 low;
  NEA sizes (0.1–3.5 km) are below the 3–50 km of the samples, so D² scaling is extrapolated; the averaged YORP
  shape of the model is a simplification.

## 10. Milestones and success criteria

| M | Deliverable | Success criterion |
|---|---|---|
| M0 ✔ | Anchors, literature, plan, feasibility | done 2026-12-19 |
| M1 ✔ (partial) | Full Gaia DR4 spectra/taxonomy; class definitions; selection function S(H, a, class) | class purity ≥ 85% on census families with known taxonomy. Achieved: C 90%, V 85%, E 84%, S 71%, K 68%; selection function still to do |
| M2 | Filter v2: structured null C3, ridge rejection, Delbo-style V-envelope family removal, K-scaled windows | Delbo 2017 and Ferrone 2023 families recovered blind in their classes at FAR < 5% (or a documented, understood miss) |
| M3 (running) | Stage A belt-wide (all classes × regions): known-family recovery table | ≥ 80% of census families with ≥ 50 class members and K > 0.1 recovered. Partial result (Tier B only): 31%, against 10% chance, with a fair contrast criterion; only dominant families stand out in crowded planes |
| M4 | Stage B ghost search + C1/C3 nulls | candidate list with global FAR per unit |
| M5 | Injection grid → efficiencies; age calibration | ε(age, N) maps per unit |
| M6 | Q1 and Q2 analysis + mock belts | planetesimal fraction vs D per class; ancient-family counts or limits |
| M7 | Public repo (`dawnstrata/ancient-asteroid-families`), README, CITATION.cff; arXiv/RNAAS-style note | — |

**What counts as a result**
- **Positive:** a new ancient-family candidate that beats the structured-null FAR at < 1% per unit,
  is localised (not a ridge), survives both w values and the Tier C cross-check, and is
  spectrally coherent (Gaia DR4 class fraction inside the V higher than outside).
- **Publishable null:**
  - "Beyond the inner belt, no ancient (> 3 Gyr) family with N(D > D_min) > N₉₀ exists in class X,
    region Y", with N₉₀ from the injection grid;
  - plus the planetesimal-fraction curves.
  - Even the null constrains Q2 (the early-depletion fraction) and Q1, since a born-small belt
    predicts many non-family 10–35 km bodies.

## 11. Open questions / needs from the user

1. **Scope of the H-only Tier C.** It is cheap, but is it wanted given the composition focus?
2. **Hand downloads (optional).**
   - SDSS MOC4 (PDS SBN, ~100 MB) and the raw NEOWISE PDS table: only if exact provenance or
     SDSS colours are wanted. SBDB covers diameters.
   - Delbo 2017 Science full text, to pin down their slope convention for V2.
3. **The DR4 reddening caveat** (arXiv 2612.11155) may matter for the S-versus-X slope boundaries.
   Classes are tuned on known families, which absorbs most of this.
