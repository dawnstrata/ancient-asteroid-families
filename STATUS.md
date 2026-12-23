# STATUS — 2026-12-19 late — all planned analyses done; nothing running

Public repo: https://github.com/dawnstrata/ancient-asteroid-families (pushed).

## Done
M1–M4, Delbo tests 1–4, figures (`src/figures.py` → `results/fig_*.png`), follow-up of the 3.117 au
feature (Themis halo), Q1 primordial-fraction limits (`src/q1_primordial.py`). See LOG.md.

## Next: see docs/IDEAS.md (ideas roadmap). Ideas 1 (null) and 2 (weak clock; Delbo ≥ 1.9 Gyr) done. Idea 4 done (all spin analyses rerun with DR4; clock retracted; Delbo much stronger). Idea 3 done (Cybele spin anomaly open; edge-sorting caveat on Delbo). Cybele anomaly: N-body reproduces the step location and sense, so it is probably dynamical (residual tension; near-real-speed run PARKED). Edge-null spin rerun done (no new family; Delbo weakened but supported; Erigone halo ruled out beyond 3 K). Ideas 5 (null) and 6 (forward-model limits; pristine < 2–3 ghosts) done. Idea 7 piloted (SPHEREx works for V ≲ 13; fails at V ≈ 18). RUNNING: idea 7b, SPHEREx photometry of 431 dark D ≥ 50 km bodies + 41 controls (main PID 10653, logs/spherex_big3.log; controls PID 10654, logs/spherex_controls_big3.log; ~3.6 min per body overall, so ~1 day). Resumable: rerun `src/spherex_asteroid.py batch ledger/spherex_targets.txt 4` and `... ledger/spherex_controls.txt 1`; then `src/spherex_bigbodies.py report`. Pre-registration: PLAN.md §9d. Next: a write-up, a halo-aware forward model, or SPHEREx star subtraction.
## Older next-step list
1. Spin-step attribution of the other unexplained features (inner 2.41, bright inner 2.17–2.24,
   middle 2.743 S): parent-family halos, or new?
2. C5 synthetic whole belts for Q1 (born-big against born-small mocks through the pipeline).
3. DONE 2026-12-19: blind spin-step search (no new family beyond chance attribution; Delbo recovered blind).
4. Write-up (RNAAS-length note or a paper).

## Open questions for the user
- None.
