# STATUS — 2026-12-25 — paper draft written; nothing running

Public repo: https://github.com/dawnstrata/ancient-asteroid-families (pushed).

## Done
M1–M4, Delbo tests 1–4, figures (`src/figures.py` → `results/fig_*.png`), follow-up of the 3.117 au
feature (Themis halo), Q1 primordial-fraction limits (`src/q1_primordial.py`). See LOG.md.

## Next: see docs/IDEAS.md (ideas roadmap). Ideas 1 (null) and 2 (weak clock; Delbo ≥ 1.9 Gyr) done. Idea 4 done (all spin analyses rerun with DR4; clock retracted; Delbo much stronger). Idea 3 done (Cybele spin anomaly open; edge-sorting caveat on Delbo). Cybele anomaly: N-body reproduces the step location and sense, so it is probably dynamical (residual tension; near-real-speed run PARKED). Edge-null spin rerun done (no new family; Delbo weakened but supported; Erigone halo ruled out beyond 3 K). Ideas 5 (null) and 6 (forward-model limits; pristine < 2–3 ghosts) done. Idea 7 piloted (SPHEREx works for V ≲ 13; fails at V ≈ 18). DONE 2026-12-24 (was running): idea 7b, SPHEREx photometry of 431 dark D ≥ 50 km bodies + 41 controls (main PID 10653, logs/spherex_big3.log; controls PID 10654, logs/spherex_controls_big3.log; ~3.6 min per body overall, so ~1 day). Resumable: rerun `src/spherex_asteroid.py batch ledger/spherex_targets.txt 4` and `... ledger/spherex_controls.txt 1`; then `src/spherex_bigbodies.py report`. Pre-registration: PLAN.md §9d. Next: a write-up, a halo-aware forward model, or SPHEREx star subtraction.
## Older next-step list
1. Spin-step attribution of the other unexplained features (inner 2.41, bright inner 2.17–2.24,
   middle 2.743 S): parent-family halos, or new?
2. C5 synthetic whole belts for Q1 (born-big against born-small mocks through the pipeline).
3. DONE 2026-12-19: blind spin-step search (no new family beyond chance attribution; Delbo recovered blind).
4. Write-up (RNAAS-length note or a paper).

## Open questions for the user
- None.

- 2026-12-23 21:40: 239/431 targets + all controls done. 17 targets FAILED on a matplotlib lazy-import race in threads (no CSV written); fixed by moving the MPath import to module top. A background waiter reruns both batches (resumable) once PID 10653 exits; logs/spherex_big3_rerun.log, logs/spherex_controls_rerun.log.

- 2026-12-24: 7b finished and reported (results/spherex_bigbodies*.txt). Pre-registered gate: V PASS, C FAIL
  (detector-3/4 calibration step; positives unmeasurable in DR1) -> S1/S2/H3 not interpretable. Post hoc
  detector-4 variant: negatives pass, positives still unmeasurable. QR3 images were skipped by a bug (fixed;
  supplement mode SPHEREX_COLLS=spherex_qr3,spherex_qr3_deep SPHEREX_SUFFIX=_qr3). 16 bodies have no DR1
  coverage; their 1-byte empty outputs were renamed results/spherex/<n>.blank (not deleted, not committed).
  Next options: QR3 supplement run (~1 day) with pre-registered detector-4 window; Gaia-band07 H3 test.

- 2026-12-24 ~09:00: 7c QR3 batches launched: targets PID 22676 then relaunched (logs/spherex_qr3_part1.log, spherex_qr3.log), controls+51 PID 22677 (logs/spherex_controls_qr3.log). Env SPHEREX_COLLS=spherex_qr3,spherex_qr3_deep SPHEREX_SUFFIX=_qr3 must be set to resume. Then: src/spherex_bigbodies.py report_qr3 and report_pooled.
- 2026-12-25 00:00: QR3 main batch had stopped at 370/431 (session teardown); relaunched, PID in ps.
- 2026-12-25 03:00: QR3 run complete (430/431; 895 has 1 exposure, failed). report_qr3: 25 measurable, V FAIL, C FAIL.
  report_pooled: V PASS, negatives pass, positives 13/19 unmeasurable -> C FAIL. H3 replication impossible. Pushed.
  Next options: Gaia-band07 H3 test (pre-register first); write-up; other roadmap items.
- 2026-12-25: 7d Gaia-band07 H3 test (PLAN §9f) null, 89% power; results/gaia_h3.txt. Next: write-up or other roadmap items (C5 mocks, spin-step attribution).
- 2026-12-25: C5 done (results/c5_mock_belts*.txt): born big disfavoured in 7-10/14 samples only if ancient Vs are sharp; blurred-V robustness: 0/14 discriminate. Next: V-blurring calibration (N-body+YORP), spin-step attribution, or write-up.
- 2026-12-25: V-blurring calibration (PLAN §9h) done: tau0 = 5 Myr chosen by old families (all models sharper than real families); C5 with physical Vs MIXED; Q1 via V statistics not settled. Next: write-up, membership-selection model for the calibration, or spin-step attribution.
- 2026-12-25: §9i membership-selection model done: old families fit for all tau0 (selection effect), so tau0 unpinned; C5 verdict tau0-dependent (50 Myr: born big disfavoured; 5: mixed; 2: none). Q1 open. Next: write-up, or tau0 from measured NEA YORP.
- 2026-12-25: §9j tau0 from measured YORP: 8 Myr (5-19); C5 primary (per-fragment tau0) MIXED -> born big not excluded; Q1 open. Next: write-up.
- 2026-12-25: Paper draft written (paper/). Next: verify flagged refs, user read-through, choose journal.
