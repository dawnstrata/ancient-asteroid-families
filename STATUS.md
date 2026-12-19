# STATUS — 2026-12-19 12:10 — PAUSED by user

**Paused.** Chain stopped at user request. Stage B and candidates are DONE (75 candidates in results/candidates_B.csv; null counts in candidates_B_nulls.csv). Injection grid partial: 13 job files in results/inject/ (resumable). To resume: `nohup caffeinate -i src/chain_M3_M5.sh > logs/chain.log 2>&1 &` (finished steps are skipped/cheap; candidates step reruns ~10 min).

## Running
- **Chain** `src/chain_M3_M5.sh` under caffeinate; PID in `ledger/chain.pid`; overview log is
  `logs/chain.log`.
  1. Stage B scan (known families removed): `logs/scan_B.log`, ledger `results/scan/B/`. Started
     09:52, ~1.5 h.
  2. Candidates: `src/candidates.py`, 20 null catalogues per job; `logs/candidates_B.log`; outputs
     `results/candidates_B.csv` and `results/candidates_B_nulls.csv`. ~0.5 h. This step is NOT
     resumable per job; if killed it reruns in full (cheap).
  3. Injection grid: `src/inject_grid.py --reps 20` (640 injections per job); `logs/inject.log`;
     ledger `results/inject/<job>.csv`, resumable per block of 16. About 4–6 h.
- After a kill or sleep, just rerun `nohup caffeinate -i src/chain_M3_M5.sh &`. Every step skips
  finished work.

## Results so far
- Stage-A recovery table: `results/recovery_table_A.csv`. 30% of the criterion set against 10% chance.
  Only populous (n > 300) families are recovered reliably. See LOG.

## Next step (when the chain finishes)
1. Efficiency maps ε(age, N, α, class, region) from `results/inject/`.
2. Compare candidate counts in real data with the null counts. Vet candidates: n_configs_pass, Gaia
   lobe class mix, H-only cross-check.
3. Q2: limits on ancient-family numbers per class and region. Q1: planetesimal fractions.
4. Create the public repo (pre-approved) with README, method, lessons and caveats.

## Open questions for the user
- OK to delete `data/gaia/truncated_50k/` (66 MB) and `data/gaia/chunks/` (~140 MB)? Both are
  superseded copies.
