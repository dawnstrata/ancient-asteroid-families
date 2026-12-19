# STATUS — 2026-12-19 08:55 (M3 running)

## Running
- **Stage A belt-wide scan.** Command:
  `caffeinate -i .venv/bin/python -W ignore src/run_scan.py --stage A --nn 200 --workers 6`
  - PID is in `ledger/scan_A.pid`; log is `logs/scan_A.log`.
  - 49 jobs (7 classes × 7 region slabs). Each job does 4 configs × 3 sides plus 200 size-permuted
    nulls.
  - Ledger: `results/scan/A/<job>.json` is written last and marks the job done; z-maps are in
    `<job>.npz`.
  - Safe to kill. To resume, rerun the same command; finished jobs are skipped.
  - Started 08:32; the largest jobs take ~22–30 min; expected total ~1.5–2 h.

## Next steps (in order)
1. When stage A finishes, run `.venv/bin/python -W ignore src/recovery_table.py`, which gives the
   known-family recovery table (M3 criterion: ≥ 80% for families with n ≥ 50 and K > 0.1).
2. Stage B: `caffeinate -i .venv/bin/python -W ignore src/run_scan.py --stage B --nn 200 --workers 6`.
3. Injection grid: `caffeinate -i .venv/bin/python -W ignore src/inject_grid.py --reps 20 --workers 6`.
   It needs stage B done; ledger is `results/inject/<job>.csv`, resumable.
4. Candidate vetting: stage-B peaks above the global 95% threshold. For each, check prominence (to
   reject ridges), presence in both a_w configurations, Gaia class coherence, and the H-only cross-check.

## Open questions for the user
- OK to delete `data/gaia/truncated_50k/` (66 MB) and `data/gaia/chunks/` (~140 MB)? Both are
  superseded copies.
- Public repo: planned after stage B plus first injection results.
