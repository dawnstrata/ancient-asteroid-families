# Ideas roadmap ("push the boat out"), agreed 2026-12-19

**Revisit this file at every session start and every phase change.** Update each item's status line;
never delete items (mark them DONE, DROPPED with the reason, or PARKED).

Core lesson so far: spin sense is far more powerful than the Yarkovsky V-shape, and we have only
~9k spin poles. Most ideas below either get more spins or use spins in new ways.

## Quick wins (data already on disk)

### 1. Do surviving planetesimals spin prograde?  — DONE 2026-12-19: NULL at 50–100 km (0.52); rerun with DR4 still null (122/236); D≥100 hint 38/59 (post-hoc)
- Pebble-accretion / streaming-instability models predict a prograde spin preference for bodies formed
  big (e.g. Johansen & Lacerda 2010 [recalled]). YORP has reset small bodies; ≳ 50 km bodies are
  barely affected.
- Test: compare the prograde fraction (and |pole latitude|) of large NON-family bodies (candidate
  surviving planetesimals) with large family members (collisional fragments) and small bodies, as a
  function of D.
- Script: `src/prograde_planetesimals.py`.
- Result: no prograde excess in family-cleaned D ≥ 50 km bodies, none relative to fragments, and no
  trend with D. D ≥ 100 km: 21/36 prograde (too few). Exploratory: non-family 10–35 km bodies are
  slightly more prograde than fragments (p = 0.03, post-hoc).
- Would be revived by idea 4 (more spins, especially for D ≥ 100 km).

### 2. Obliquity as an age clock  — DONE 2026-12-19, then RETRACTED with DR4 spins: family-level trend vanishes (47 families, ρ = +0.07); clock unusable; see LOG
- YORP drives spin axes to extreme obliquities over Gyr, so the |β| distribution of a family's members
  sharpens with age.
- Calibrate on census families with known ages; then date the Delbo family and the halos (Themis
  etc.) independently of the V-shape.
- Script: `src/obliquity_clock.py`.
- Result: a coarse young/old discriminator only (leave-one-out coverage 57%). The Delbo and Themis-halo
  legs both read ≥ ~2 Gyr. More spins (idea 4) would sharpen the calibration a lot.

### 3. Quiet regions: Cybele (3.3–3.7 au), Hungaria (1.8–2.0 au, high i), Phocaea  — DONE 2026-12-19: no new V-family; Cybele limit; CYBELE SPIN ANOMALY at ~3.41 au (open); edge-sorting caveat for Delbo
- V-shape sensitivity is good only where uncrowded. Re-run the pipeline with new REGIONS (check
  proper-element coverage first). Phocaea had a spin vertex but was not recovered blind.
- Scripts: `src/quiet_regions.py`, `src/edge_sorting.py`.
- Result: V-candidates are all halos or edge artefacts. Cybele dark is the only sensitive sample (72–90%)
  and has 0 candidates. A resonance-edge sorting model was added as a new null.

## New follow-ups from idea 3 (2026-12-19)
- **Cybele spin anomaly:** retrograde 72–76% inward of 3.40, 10–20% outward of 3.43, across both
  catalogues, sizes and inclinations, strongest at D ≥ 15 km. Next steps: secular spin-orbit
  resonance check (s6 / Cassini states); a drift-plus-YORP forward simulation with resonances;
  Gaia/WISE density or albedo by side; literature (Ďurech & Hanuš 2023 note an asymmetry).
  — PARTLY DONE 2026-12-20: the 1-D physical edge-sorting model fails by dlnL −22.6 against the
  step model. No sign of spin-orbit resonances (S1) or a composition difference. The step sits
  exactly at the zone midpoint.
  — N-BODY DONE 2026-12-20: the real resonance structure reproduces the step's location (~3.42,
  the midpoint of the effective zone 3.31–3.55) and sense. The pre-registered fit is still worse
  than a step model (−101 vs −77; exploratory with contamination −88). Slower drift fits better,
  so the acceleration blunts the sorting. **Now: probably dynamical edge sorting, with residual
  tension (sharpness, large bodies). Not a family candidate.** Optional: a near-real-speed run
  (≥ 10× longer, more particles, YORP reversals) — PARKED.
- **Edge sorting for the main-belt spin scan:** rerun the blind spin-step attribution with an
  edge-sorting null per resonance-bounded zone. The Delbo location competes with 2.474 after edge
  modelling.
  — DONE 2026-12-21 (`src/spin_scan_edge.py`): still no new family (unattributed at chance in both
  edge sets). Delbo WEAKENED: p < 0.01 with all edges, p ≈ 0.05 with major edges. Erigone's halo
  cannot explain the retrograde excess beyond 3 K_Erigone (0.69, p = 6e-5).

## Big swings

### 4. Spin senses from Gaia DR4  — DONE 2026-12-19: DR4 poles ingested (36k combined); all spin analyses rerun; Delbo spin 146/201 retrograde, step 2.358; Nysa-Polana caveat resolved
- ~5.5 yr sparse photometry for ~150k+ asteroids, against 9k DR3 spin solutions.
- First check whether DR4 already publishes spin/pole solutions, and the size of the epoch tables.
- Scope result: YES. gaiadr4.sso_source has pole_lat/long, spin_period and inversion flags, with no
  epoch download needed. Sign convention: β = pole_lat × sign(spin_period). Combined with Ďurech:
  ~35k spins (3.8×); Delbo leg 26 → 190 bodies; families with ≥ 20 spins 22 → 52. Loader
  `src/dr4_spins.py`.
- Would make the spin-step detector far more powerful than V-shapes, settle Delbo vs Polana, and
  strengthen idea 1.

### 5. Joint detector: V-shape + spin step + Gaia spectrum  — DONE 2026-12-21: NULL (not useful; permutation-null statistics saturate on real data)
- One likelihood per candidate family; injection-calibrated with simulated spins. May reach 4 Gyr
  families in the inner belt.
- Script `src/joint_detector.py`. Joint excess efficiency +0.07 = the V-shape alone; stage A gives 0.29
  recovered against 0.25 shifted. Stage-B maps saturate at the permutation ceiling. Would need
  structured nulls for both terms; PARKED.

### 6. Whole-belt forward model (hierarchical Bayesian "ghost-family deconvolution")  — DONE 2026-12-21 (simplified map-level version): first limits in 6 of 14 albedo samples; pristine zone < 2–3 ghosts of 120
- Mixture of families (age, size distribution, Yarkovsky/YORP) plus primordial background, through
  the measured selection function → posteriors on the number of ancient families and the primordial
  fraction (real answers to Q1/Q2, not limits). The efficiency maps and selection function exist.

- Script `src/forward_ghosts.py`. Validated (91% coverage, 66% sensitivity). Real maps exceed the ghost-free
  model in 12 of 14 samples (halos and dynamics), so most samples stay unconstrained. A full version would model
  the known-family halos explicitly (that would be the next step).

### 7. Hydrated vs anhydrous ghost families with SPHEREx 3-µm spectra  — PILOT DONE 2026-12-22, PARKED: works for V ≲ 13 (Nemausa's 3-µm band clear), fails at V ≈ 18 (star confusion)
- Splits dark families by hydration; links to meteorite groups and to Bennu/Ryugu source families
  (Delbo vs Polana/Eulalia). Asteroid extraction from SPHEREx is a project in itself.
- Pilot `src/spherex_asteroid.py`: systematic −0.25 px pointing offset found and corrected. Family members (V ~ 18) need
  star subtraction with static-sky templates, a thermal correction and member stacking. The large-body version
  (D ≳ 50 km dark bodies, V ≲ 14) is possible now and would test the prograde-planetesimal hint for hydration.
- 7b large-body survey (pre-registered PLAN §9d) — DONE 2026-12-24, CONTROLS FAILED (honest null; data-limited):
  431 dark D ≥ 50 km bodies + 41 controls, DR1 only. 118 measurable. Gaia 0.7-µm cross-check passes (ρ = +0.36,
  p = 3e-5), but S-type negatives come out 38% "hydrated": a ~17% calibration step at the detector-3/4 boundary
  (2.42 µm) inside the pre-registered continuum window. Positives 13, 19 unmeasurable in DR1. So S1/S2/H3 are not
  interpretable. Post hoc (detector-4 continuum): negatives pass (0.10), positives still unmeasurable; H3 hint
  prograde 7/10 vs retrograde 1/7 hydrated (p ≈ 0.04–0.05, N = 17, retrogrades mostly outer belt): NOT a result.
  Next: (a) QR3 supplement (most bodies' images are QR3; skipped by a bug), with the detector-4 window
  pre-registered; (b) a pre-registered Gaia-band07 version of H3 (no SPHEREx needed, larger N).
- 7c QR3 supplement (pre-registered PLAN §9e) — DONE 2026-12-25, CONTROLS FAILED AGAIN (data-limited null):
  QR3 adds few exposures for most bodies (median 111 candidates, 18 usable; 2 in the band). QR3 alone: 25 measurable,
  V fails (rho +0.19, p 0.18), positives unmeasurable -> the pre-registered independent H3 replication is impossible
  (N = 5 at D >= 100 km). Pooled DR1+QR3 (releases agree to 2-4%): V passes (rho +0.42, p 3e-7), S-type negatives
  pass (1/13), but (13) and (19) remain unmeasurable -> C FAIL. Pooled H3 8/13 vs 1/10 (p 0.03) rests mostly on the
  already-seen DR1 data: not a finding. SPHEREx public data cannot settle H3 for now. Remaining route: (b), or a
  later SPHEREx release with more 2.75-3.0 um coverage.  — (a) DONE; (b) DONE, see 7d
- 7d Gaia 0.7-µm H3 test (pre-registered PLAN §9f) — DONE 2026-12-25, NULL (H3 "no difference" stands):
  46 unseen dark D ≥ 100 km bodies: median band07 prograde +0.0077 vs retrograde +0.0069, zone-stratified p = 0.84.
  Controls flat (dark 50-100 km p = 0.96, N = 178; bright p = 0.08). No difference at 20-50 or 10-20 km either
  (N = 632, 2415). Power (post hoc): the SPHEREx-hint effect would be detected 89% of the time. The prograde
  hydration hint lived only in the already-seen bodies: a chance pattern. Idea 7 line CLOSED.

## Smaller follow-ups noted along the way
- Spin-step attribution of the remaining unexplained V-features (inner 2.41, bright inner 2.17–2.24,
  middle 2.743 S).  — TODO
- C5 synthetic born-big / born-small mock belts through the pipeline (Q1).  — DONE 2026-12-25 (PLAN §9g):
  pre-registered result: with V-shapes as sharp as our injection model, born big (all non-family D ≤ 50 km bodies
  = fragments of 2–4.5 Gyr families) is disfavoured in 7–10/14 samples (all inner and middle, pristine; never the
  outer belt), with power ≥ 0.8 almost everywhere. Post-hoc robustness: with blurred Vs (uniform fill, ×/÷1.65 K
  scatter) born-big belts are indistinguishable from born small (0/14 samples discriminate). So V-shape statistics
  settle Q1 only if ancient Vs stay sharp; that is the open physical question (Delbo's family suggests some do).
  Possible follow-up: calibrate V blurring with N-body+YORP ageing of a synthetic family to 4 Gyr.
  — DONE 2026-12-25 (PLAN §9h, `src/v_blur.py`): 1-D Yarkovsky + YORP-cycle ageing (not full N-body); the
  pre-registered old-family check picked tau0 = 5 Myr, the most blurred grid value (real old families are even more
  centrally concentrated than any model: 0.36 vs 0.57-0.74, partly membership bias). C5 with it: MIXED (5-8/14
  discriminate; born big disfavoured in 0-1 samples except BB-wide-240, 5 dark samples). Slower YORP (15/50 Myr)
  gives sharp Vs and 5-10 disfavoured, but fits real families worse. Q1 via V statistics: not settled.
  Possible follow-up: model the real families' membership selection (HCM cut + interlopers) to calibrate tau0
  properly; a bigger ejection core for 200-300 km parents.
  — DONE 2026-12-25 (PLAN §9i, `v_blur.py check_sel`): with interlopers + wing truncation + escape-speed core, all
  tau0 (2-50 Myr) fit the old families (deviation 0.039-0.047): the profiles are a selection effect and do not pin
  tau0. Rule picked 50 Myr -> C5 (+core): born big disfavoured in 6-9/14 in all variants (pre-registered verdict
  "disfavoured given the ageing model"). Post hoc tau0 5: mixed; tau0 2: no discrimination. Q1 hinges on tau0.
  Possible follow-up: constrain tau0 from measured YORP accelerations of km-sized NEAs (rough recalled values
  suggest ~3-30 Myr in this model's units; needs care with the model's normalisation).
  — DONE 2026-12-25 (PLAN §9j): 12 Durech+2024 YORP detections -> tau0 median 8 Myr (68% 5-19; spread 1.8-87).
  C5 primary (per-fragment tau0 draws): MIXED (disfavoured 0,0,1,0,1,3); single 8 Myr: disfavoured 3-6 dark samples
  in all variants; P0 brackets 4 h mixed / 10 h none. Born big not excluded once YORP diversity is included. Q1 open.
- Write-up (RNAAS-length note or paper).  — FIRST FULL DRAFT 2026-12-25: paper/ancient_families_paper.tex (10 pp, PDF built). To do before submission: verify the dagger-marked references (Hanus 2011, Vokrouhlicky 2006) and et-al author lists; choose journal (PSJ/Icarus) and convert class; co-author/user read-through.
