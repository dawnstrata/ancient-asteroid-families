# Ancient asteroid families: a composition-split, belt-wide Yarkovsky V-shape search

This is a blind search of the whole main belt for old, dispersed ("ghost") collisional families. The search
looks for the Yarkovsky V-shape that a family traces in proper semimajor axis *a* against 1/*D*. It is split
by **composition** (Gaia DR4 reflectance spectra plus WISE albedo) and by inclination. Every detection
threshold is calibrated against controls, and sensitivity is measured with injected synthetic families.
Null results are reported as results.

**The science questions**
1. **Born big or born small?** Did asteroids form directly at ~100 km (streaming instability) or grow
   from small bodies? This is tested through the size distribution of bodies that belong to no family.
2. **How many ancient families survive, and how old are they?** This bears on early depletion of the belt.

**Write-up:** a full draft paper is in [`paper/ancient_families_paper.pdf`](paper/ancient_families_paper.pdf) (source [`paper/ancient_families_paper.tex`](paper/ancient_families_paper.tex)).

**Status as of 2026-12-19:** the full scan, injections, vetting, limits, the Delbo tests, the 3.117 au
follow-up and a first Q1 analysis are done. The running log is [`LOG.md`](LOG.md) and the plan is [`PLAN.md`](PLAN.md).

## Data
All data are public. They are streamed or cached locally and **not** redistributed here.

| Data | Use |
|---|---|
| Nesvorný et al. synthetic proper elements, 1.25 M asteroids (Proper25) | *a*, *e*, sin *i*, *H* |
| Nesvorný et al. family census (335 families, with C₀ and ages) and AstDyS family list | known families |
| NEOWISE diameters and albedos via JPL SBDB (135k) | *D*, *p*<sub>V</sub> |
| Gaia DR4 asteroid reflectance spectra (100k) | composition classes C, D, S, X, V; "Sd" interlopers |
| Spin poles: Ďurech & Hanuš 2023 (Gaia DR3), Ďurech et al. 2019 (Lowell), 2020 (ATLAS), plus Gaia DR4 `sso_source` poles (flags 0/16/64; ~36k asteroids combined) | spin-sense tests |

## Method (summary)
- **Statistic.** A family with vertex *a*<sub>c</sub> and width *K* occupies |*a* − *a*<sub>c</sub>| ≤ *K*/*D*. The scan tests the drop in
  object density across the V border with an exact binomial test (inner vs outer lobe). Four configurations
  are used: fractional bands, *a*<sub>w</sub> = 0.03 and 0.056 au lobes (as in Bolin et al. and Delbo et al.),
  and a "void" statistic for empty regions beyond the border. Each is run on the left leg, the right leg and
  both legs.
- **Samples.** 7 classes (dark, bright, C, D, S, X, V) × 4 regions × inclination slabs make 49 jobs. Size cuts
  are set by the measured WISE completeness (50% at *H* ≈ 15).
- **Stage A** scans everything. **Stage B** first removes every known family by its own *H*-based V envelope.
- **Controls.**
  - Size-permuted catalogues (200 per job) give each configuration's 95% global-max threshold.
  - **Lesson:** on real belt data that threshold is exceeded almost everywhere. A detection therefore also
    has to pass a **contrast** test: it must beat 90% of same-*K* boxes at all other vertices.
  - The rule was fixed in [`src/criteria.py`](src/criteria.py) *before* stage B was run.
- **Injections.** 27,264 synthetic families: ages 1–4 Gyr, 15–120 members, two size-distribution slopes,
  measured selection function. Efficiency is reported as the **paired excess**: P(detected | injected) −
  P(detected | real map alone, same position).

## Results
![recovery](results/fig_recovery_A.png)

**Known families (stage A).** Under the contrast rule, 30% of families with ≥ 50 members and *K* > 0.1 are
recovered, against a 10% chance rate. Recovery depends strongly on how many members a family has in the
sample: about 5% for 30–100 members, 50% above 300. Eos, Eunomia, Themis, Koronis, Hygiea, Gefion, Ursula,
Aegle and Dora are recovered.

![sensitivity](results/fig_sensitivity.png)

**Sensitivity (paired excess efficiency, belt average):**

| members in sample | 1 Gyr | 2 Gyr | 3 Gyr | 4 Gyr |
|---|---|---|---|---|
| 15 | 0.06 | 0.02 | 0.01 | 0.00 |
| 30 | 0.16 | 0.08 | 0.04 | 0.01 |
| 60 | 0.36 | 0.21 | 0.11 | 0.06 |
| 120 | 0.57 | 0.37 | 0.22 | 0.13 |

Ancient families can be detected only in uncrowded samples: S-type in the outer belt (≈ 0.6 at 4 Gyr) and
D-type in the middle and outer belt (≈ 0.3). **In the inner belt, and for bright and S-type bodies in the
middle belt, the method has essentially no sensitivity at 3–4 Gyr.**

![candidates](results/fig_candidates.png)

**Candidates (stage B).**
- 75 candidates against 6.4 ± 1.5 in null catalogues. They group into 47 distinct features.
- 24 features have mundane explanations: a mean-motion resonance, a region edge, or an implied age above
  4.6 Gyr.
- Proximity to a known family vertex fires at the *chance* rate, so it is not used to explain candidates
  away.
- **23 features are unexplained**, mostly at implied ages of 0.4–2 Gyr. Four are at ≥ 3 Gyr. The strongest
  is a dark/C feature in the outer belt at *a*<sub>c</sub> ≈ 3.117 au, detected by all four configurations.
- **Follow-up of the 3.117 au feature** ([`src/followup_3117.py`](src/followup_3117.py)): it is a real
  Yarkovsky divergence. With the combined spin catalogue, spin sense flips at ~3.17 au (global p < 0.003),
  close to the flip measured the same way on Themis's own members (3.140 au; bootstrap P = 0.17 that the
  halo flips earlier; Hygiea at 3.154 also contributes). With Ďurech poles alone the two agreed to
  0.006 au. The implied age
  (3.4 Gyr) matches Themis. **It is best explained as Themis's extended halo, not a new family.** Other
  unexplained features near large old families are probably halos too.
- [`results/features_B.csv`](results/features_B.csv) lists them. **They are candidates, not discoveries.**

**Limits.** [`results/limits_B.csv`](results/limits_B.csv) gives 90% upper limits on hidden 3–4 Gyr
families. Every unexplained candidate is conservatively treated as a possible ghost family.
- Limits exist in only 16 of 41 samples. Examples:
  - S-type, outer belt: fewer than ~3 hidden families with ≥ 120 members per slab.
  - D-type, middle and outer belt: fewer than ~3–8.
- The inner belt is unconstrained.
- **The V-shape method cannot give a belt-wide count of ancient families with current surveys.**

**The Delbo et al. (2017) ancient dark inner-belt family.** It is not found blind, which is consistent with
its measured sensitivity of ~10% at 4 Gyr and 60 members. Targeted tests, pre-registered in each script's
docstring, all point the same way:

![Delbo spin test](results/fig_delbo_spin.png)

- **Spin sense** ([`src/delbo_spin.py`](src/delbo_spin.py)).
  - Spin poles: Ďurech DR3/Lowell/ATLAS (~9k) plus Gaia DR4 (validated at 95–96% sign agreement against
    Lowell and ATLAS; [`src/dr4_spins.py`](src/dr4_spins.py)). Ďurech-only results are kept in
    [`results/durech_only/`](results/durech_only/).
  - Positive control: inward legs of known families are 66% retrograde against 34% on outward legs
    (p ~ 10⁻²¹⁶).
  - Non-family dark bodies inside Delbo's inward leg are **73% retrograde (146/201)**, against 52% for
    bright bodies in the same place (Fisher p = 2 × 10⁻⁷; binomial against 0.5, p = 5 × 10⁻¹¹). With
    Ďurech poles alone it was 23/27.
  - Step model: the spin data alone place the retrograde-to-prograde switch at **a = 2.358 au**
    (1σ 2.354–2.372; global p < 0.003). That is Delbo's 2.366 au, not the neighbouring Polana (2.42)
    or Eulalia (2.49). Caveat: with resonance-edge sorting modelled, a step near 2.47 au competes, and with major
    resonances only the 2.36 step is borderline (p ≈ 0.05; see the blind spin-step search). Overall:
    **supported, with caveats, not confirmed**.
  - This independently re-tests Athanasopoulos et al. (2022, 31/46 retrograde); the spin samples partly
    overlap.
- **Targeted void** ([`src/delbo_targeted.py`](src/delbo_targeted.py)), 5–50 km: 0 bodies against 4.4
  expected beyond the border. Size-permutation p = 0.001, and none of 65 other vertex positions in the same
  data does as well. Below 5 km, WISE incompleteness makes voids everywhere.
- **Gaia spectra** ([`src/delbo_spectra.py`](src/delbo_spectra.py)) are uninformative about coherence. They
  do show that the leg differs from the Nysa-Polana family.

**Blind spin-step search** ([`src/spin_scan.py`](src/spin_scan.py), [`src/spin_attrib.py`](src/spin_attrib.py))
- A second, independent family detector. Inside a family's V, members inward of the vertex spin
  retrograde and members outward spin prograde. The detector uses ~36k spin poles (Ďurech + Gaia DR4),
  with significance from permuted spin signs.
- **Stage A:** it recovers 89% of the 45 families with a measurable spin vertex (shifted positions:
  74%). The belt is full of spin-sense steps.
- **Stage B (non-family bodies):** without being told where to look, it finds the dark inner-belt step at
  2.372 au, which is **Delbo's family recovered blind**.
- Beyond that, unattributed steps are not significantly more common than chance attribution predicts
  (30 against 26.6, p = 0.28). Most steps sit at known-family halos.
- **No new ancient family is found.** Steps at mean-motion resonances are *rarer* than chance
  (7 against 15.6).
- **Rerun with a resonance-edge null** ([`src/spin_scan_edge.py`](src/spin_scan_edge.py)): each step
  must beat a fitted edge-sorting model in its resonance-bounded zone.
  - Unattributed steps are still at the chance level (13 against 13.3 with major resonances; 8 against
    9.1 with all), so **still no new family**.
  - Delbo's step survives with all resonances as edges (p < 0.01) but is borderline with major ones
    only (p ≈ 0.05).
- Erigone check ([`src/erigone_check.py`](src/erigone_check.py)): the young dark Erigone family has its
  vertex at 2.369 au. But the inward-leg dark bodies are still 69% retrograde (p = 6 × 10⁻⁵) at up to
  18× Erigone's V-width, beyond the reach of a young family's halo.
- Nysa-Polana check ([`src/np_spin_vertex.py`](src/np_spin_vertex.py)): with the larger sample, the
  complex's bright (Nysa) members flip at 2.398 au (68% bootstrap 2.398–2.414) and its dark members at
  ~2.43 au (weak, 108 spins). Neither matches the dark non-family flip at 2.358, so the Delbo step is
  not the Nysa-Polana halo. (With Ďurech poles alone, the bright members appeared to flip at 2.356.)

**Spin-axis "clock"** ([`src/obliquity_clock.py`](src/obliquity_clock.py))
- Sunlight (YORP) pushes spin axes to extreme tilts over billions of years, so older families should
  have more extreme poles.
- **Not supported with the full spin sample.** With Ďurech poles alone, 21 families showed the trend
  (ρ = +0.46). With Gaia DR4 added, 47 families show none (ρ = +0.07, p = 0.33). The same 21
  families also lose it (ρ = +0.20), so the first result was most likely a small-sample fluctuation.
  Leave-one-out dating fails (ρ = +0.04).
- The pooled body-level age term is still positive (z = 2.9), and Delbo's leg has more extreme poles
  than the dark bodies around it (78% against 68%, p = 0.01; exploratory). But without a working
  calibration this gives no age. **The clock is not used as evidence.**

**Quiet regions and a resonance-edge null** ([`src/quiet_regions.py`](src/quiet_regions.py), [`src/edge_sorting.py`](src/edge_sorting.py))
- The Hungaria, Phocaea and Cybele zones lie outside the main scan. In each, every V-shape candidate is
  a known-family halo or a resonance-edge artefact.
- The dark Cybele sample is sensitive: 72–90% efficiency for 4 Gyr families with 60–120 members. It
  has no candidates.
- New null: resonances sort spin senses (Hanuš et al. 2011), so a zone bounded by resonances can show
  a fake mid-zone spin flip. Fitting this explicitly:
  - Delbo's step near 2.36 au still beats edge sorting alone, but a step near 2.47 au fits comparably
    well, so **Delbo's location is not uniquely pinned down once edge sorting is modelled**.
  - **Open anomaly** ([`src/cybele_anomaly.py`](src/cybele_anomaly.py),
    [`src/cybele_forward.py`](src/cybele_forward.py)):
    - Non-family Cybele bodies are ~75% retrograde inward of 3.40 au and ~85% prograde outward of
      3.43 au. This holds in independent spin catalogues and at all sizes.
    - A physical simulation of edge sorting (drift at the measured tilts, densities 1.0–2.5 g/cm³,
      YORP spin reversals, removal at the 2:1 and 7:4 resonances) fails to reproduce the sharpness:
      Δ log-likelihood −22.6 against a step model. It predicts a 50/50 mix for ≥ 20 km bodies where
      the data show a clean flip.
    - No sign of spin-orbit resonances or a composition change.
    - The flip sits exactly at the zone midpoint, which hints at dynamics.
    - **N-body check** ([`src/cybele_nbody.py`](src/cybele_nbody.py); REBOUND with Jupiter, Saturn and
      accelerated Yarkovsky drift): the real resonance structure reproduces the flip's location
      (~3.42 au, the midpoint of the effective zone 3.31–3.55) and its direction. The fit is still
      worse than a free step model (log-likelihood −88 to −101 against −77), and slower drift fits
      better, so the acceleration probably blunts the sorting.
    - **Most likely resonance-edge sorting, with residual tension. Not a family candidate.**

**SPHEREx 3-µm pilot** ([`src/spherex_asteroid.py`](src/spherex_asteroid.py), [`docs/spherex_asteroids.png`](docs/spherex_asteroids.png))
- Forced photometry along asteroid tracks in public SPHEREx DR1 images.
- It recovers a clear 3-µm hydration band in (51) Nemausa.
- It fails at V ≈ 18, the brightness of ghost-family members: there the 6″ pixels are confused by
  field stars. Parked until star subtraction is added.


**SPHEREx 3-µm survey of large dark asteroids (pre-registered; controls failed)** ([`src/spherex_bigbodies.py`](src/spherex_bigbodies.py), [`results/spherex_bigbodies.txt`](results/spherex_bigbodies.txt))
- 431 dark asteroids (pV < 0.10, D ≥ 50 km) plus 41 controls, photometered in SPHEREx DR1; 118 have enough points
  for a 3-µm depth (median 2 points inside 2.75–3.0 µm).
- The 3-µm depth correlates with Gaia's independent 0.7-µm hydration band (ρ = +0.36, p = 3×10⁻⁵).
- But the pre-registered controls fail: S-type (anhydrous) bodies show a fake depth from a ~17% calibration step at
  the 2.42 µm detector boundary, and two of three hydrated positives have too few DR1 points. By the
  pre-registration, no hydration-by-zone, Delbo or spin-sense result is claimed.
- A post-hoc variant avoiding the detector boundary fixes the negatives ([`results/spherex_bigbodies_posthoc_d4.txt`](results/spherex_bigbodies_posthoc_d4.txt));
  a prograde-more-hydrated hint among D ≥ 100 km bodies (7/10 vs 1/7) is too small and post hoc to count.
- A pre-registered supplement with the later quick-release images (QR3) and a detector-safe continuum
  ([`results/spherex_bigbodies_pooled.txt`](results/spherex_bigbodies_pooled.txt), [`results/spherex_bigbodies_qr3.txt`](results/spherex_bigbodies_qr3.txt))
  fixes the S-type false positives, but two of three hydrated controls still have too few points, so the controls
  fail again. QR3 alone is too thin (25 measurable bodies) to replicate the spin-sense hint. Verdict: public
  SPHEREx data do not yet allow a controlled hydration survey of large asteroids.

**Gaia test of the spin-sense hydration hint (pre-registered; null)** ([`src/gaia_h3.py`](src/gaia_h3.py), [`results/gaia_h3.txt`](results/gaia_h3.txt))
- Gaia DR4's 0.7-µm aqueous-alteration band, for 46 large dark asteroids not looked at before, shows no difference
  between prograde and retrograde rotators (p = 0.84, permuting spin labels within belt zones). Controls and
  smaller size bins are also flat.
- The test would have caught the SPHEREx-sized effect 89% of the time, so the earlier hint was most likely chance.

**Forward model of ghost families** ([`src/forward_ghosts.py`](src/forward_ghosts.py))
- Rather than detecting families one at a time, I compare the whole-map V-shape and spin-step
  structure of each sample with simulated belts that contain k planted 2.5–4.5 Gyr families.
  Validated on mocks: 91% coverage.
- Real maps have more structure than ghost-free belts in 12 of 14 samples (known-family halos,
  dynamics), so most limits are loose. Where it constrains:
  - **pristine zone (2.82–2.96 au): fewer than 2–3 ancient families of 120 members per inclination
    slab**, and fewer than 5–8 of 60 members;
  - dark middle-high-i and bright outer-high-i: fewer than 8 of 120 members.
- These are the first 4 Gyr limits in the albedo-split samples, where counting candidates had given
  none.

**Joint detector (null)** ([`src/joint_detector.py`](src/joint_detector.py))
- Combining the V-shape and spin-step statistics, each against its own permutation null, does not
  improve sensitivity. At 4 Gyr with 60 members it reaches +0.07 excess efficiency, the same as the
  V-shape alone.
- On real data, both terms beat every permutation almost everywhere, so a useful joint detector would
  need structured nulls.

**Q1: born big or born small?** ([`src/q1_primordial.py`](src/q1_primordial.py))

![Q1](results/fig_q1_primordial.png)

- A wide V absorbs almost every small body near it, so the raw share of bodies outside all V's is partly
  geometry. Instead we give a 90% **upper limit on the primordial fraction**: the bodies outside every
  family envelope, divided by what a uniform-in-*a* background would leave there (Monte Carlo
  acceptance). Every non-family body is conservatively counted as primordial.
- **Known families only:**
  - Above ~15–35 km the primordial fraction is unconstrained in every class and region.
  - At 5–15 km, at least 10–55% of bodies are family fragments.
  - Born-small is not excluded anywhere.
- **Counting the Delbo et al. (2017) family as real** (supported here by spins):
  - Dark inner-belt bodies are **≤ 8–23% primordial at 5–10 km and ≤ 10–12% at 10–15 km** (90%).
  - Unconstrained above ~15 km, where there are only tens of bodies.
  - So nearly all small dark inner-belt asteroids are family fragments, as born-big predicts. The result
    rests on Delbo's V.
- The transition size, and the rest of the belt, stay open. Current sensitivity to 3–4 Gyr families is
  too low.

## Lessons
- **A size-permutation null is necessary but not sufficient.** Real belt structure (resonances, family
  halos, survey edges) exceeds its threshold almost everywhere. A position-contrast test is needed.
- **Raw injection efficiency overstates sensitivity.** The detection rule fires at 0–61% of injection
  positions even with nothing injected. Report the paired excess.
- **Purer composition classes do not help the V search.** Purity costs members, and membership drives
  detection.
- **Spin sense is the most powerful independent test of an ancient family**, much stronger than the
  V-shape statistic itself. Fitting where the spin sense flips also attributes a feature to its parent: it
  located Delbo's vertex and tied the 3.117 au feature to Themis. Run blind over the whole belt, it
  recovers 89% of spin-rich families, but in crowded regions vertex matching is only weakly
  discriminating.
- **Removing known families by their V envelope leaves the extended halos of old, large families.**
  These halos then show up as "new" V-shapes.

## Caveats
- Proper elements, diameters and classes carry their own errors. WISE completeness is modelled only
  in *H*, per region.
- The injected families are simple: Gaussian-concentrated V with a power-law size distribution. No
  YORP-cycle or resonance-removal dynamics are modelled.
- No dynamical simulation of a synthetic belt was run. The position null stands in for it.
- Ages use the Nesvorný/Ferrone calibration (ρ = 2.5 g cm⁻³).

## Reproduce
```bash
python3.11 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python src/fetch_data.py            # resumable; ~1 GB cache in data/
.venv/bin/python src/catalog.py && .venv/bin/python src/families.py && .venv/bin/python src/classes.py && .venv/bin/python src/classes.py --build
.venv/bin/python src/selection.py
src/chain_M3_M5.sh                            # stage A, B, candidates, injection grid (~8 h, resumable)
.venv/bin/python src/recovery_table.py; .venv/bin/python src/inject_baseline.py
.venv/bin/python src/vet_candidates.py; .venv/bin/python src/limits.py
.venv/bin/python src/delbo_spin.py; .venv/bin/python src/delbo_targeted.py; .venv/bin/python src/delbo_spectra.py
```

## Credit
Craig Walton ([ORCID 0000-0003-2659-644X](https://orcid.org/0000-0003-2659-644X)), with Claude (Anthropic) as
coding assistant. Code: MIT ([`LICENSE`](LICENSE)). Results: CC BY 4.0 ([`LICENSE-DATA.md`](LICENSE-DATA.md)).
Prior work is reviewed in [`docs/LITERATURE.md`](docs/LITERATURE.md).

**C5: born-big vs born-small mock belts (pre-registered; result hinges on V sharpness)** ([`src/c5_mock_belts.py`](src/c5_mock_belts.py), [`results/c5_mock_belts.txt`](results/c5_mock_belts.txt), [`results/c5_mock_belts_blur.txt`](results/c5_mock_belts_blur.txt))
- Mock belts where every small non-family asteroid is a fragment of an ancient (2–4.5 Gyr) family of a big parent
  ("born big") are compared with a structureless background ("born small"), using the same map statistic as the
  forward model.
- If ancient families keep V-shapes as sharp as young ones, born big is disfavoured in 7–10 of 14 samples (inner,
  middle and pristine belt; not the outer belt).
- If their Vs are blurred (members spread through the V, scatter in the Yarkovsky width), born-big belts look like
  born-small ones in every sample. The V-shape method alone therefore cannot answer Q1 until the sharpness of
  4-Gyr-old Vs is known.

**V-blurring calibration (pre-registered; Q1 stays open)** ([`src/v_blur.py`](src/v_blur.py), [`results/v_blur_check.txt`](results/v_blur_check.txt), [`results/c5_mock_belts_phys5.txt`](results/c5_mock_belts_phys5.txt))
- Synthetic families were aged with a 1-D Yarkovsky drift + YORP spin-cycle Monte Carlo (not a full N-body run).
  The YORP timescale τ0 was chosen from a grid (5/15/50 Myr for a 1-km body) by matching the V profiles of 18 real
  families older than 1 Gyr.
- Real old families are more centrally concentrated than any model (median edge statistic 0.36 vs 0.57–0.74;
  membership truncation and interlopers bias this), so the most-blurred model (τ0 = 5 Myr) was chosen.
- With it, C5 is mixed: 5–8 of 14 samples discriminate; born big is disfavoured in 0–1 samples for five of the
  six family variants and in 5 dark samples for the largest, widest-age variant. Diffusion changes little.
- With slower YORP (15 or 50 Myr), Vs stay sharp and born big is disfavoured in 5–10 samples, but those models are
  further from the real old families. Conclusion: V statistics do not settle Q1.

**Membership-selection model (pre-registered; supersedes the τ0 choice above)** ([`results/v_blur_sel.txt`](results/v_blur_sel.txt), [`results/c5_mock_belts_phys50_core.txt`](results/c5_mock_belts_phys50_core.txt))
- Adding to the mock families what real family lists do (interlopers, cut-off wings, and an ejection core
  scaled to the parent's escape speed) makes every model fit the 18 old families (median deviation 0.039–0.047
  for τ0 = 2–50 Myr). The centrally concentrated look of real families is a selection effect.
- But then the old families no longer pin τ0. The pre-registered rule picks 50 Myr by a hair. With it (plus the
  core), born big is disfavoured in 6–9 of 14 samples in every variant: the pre-registered verdict is "born-big
  belts disfavoured, given the ageing model".
- Post-hoc robustness at the equally good τ0 = 5 and 2 Myr: mixed (0–5 samples) and none (0 samples). So the
  Q1 answer is set by the YORP timescale of km-sized bodies, which these data cannot fix. Q1 remains open.

**τ0 from measured YORP spin-ups (pre-registered)** ([`results/v_blur_yorp.txt`](results/v_blur_yorp.txt), [`results/c5_mock_belts_yorp6h_core.txt`](results/c5_mock_belts_yorp6h_core.txt))
- The 12 reliable YORP detections (Ďurech et al. 2024, A&A 682, A93, Table 1; orbits from JPL SBDB), scaled
  to a 1-km body at 2.5 au, give τ0 = 8 Myr (median; 68% interval 5–19 Myr; individual values 1.8–87 Myr),
  right in the range where the C5 verdict flips.
- Primary run (each fragment gets its own τ0 from the 12 measured values): **mixed**. Born big is disfavoured in
  0–1 samples for five of the six variants and in 3 dark samples for the largest, widest-age one.
- With one τ0 = 8 Myr for every fragment: born big disfavoured in 3–6 dark samples in all variants. Brackets
  (rotation scale 4 h / 10 h): mixed / none.
- So with realistic YORP diversity, belts made only of ancient big-parent fragments are not excluded by
  V-shape statistics. Q1 stays open; the strongest hint against born big comes from the dark inner and middle
  belt. Caveat: YORP detections favour strong YORP, and NEAs are smaller than the sample bodies.
