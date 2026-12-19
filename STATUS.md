# STATUS — 2026-12-19 (plan approved; M1 done, M2 done as a documented partial recovery)

## Running
Nothing is running. The Gaia DR4 fetch finished: 100,648 spectra, `data/gaia/dr4_*.csv`, chunk files
in `data/gaia/chunks/`.

## Ledger position
- `data/merged.parquet` rebuilt with full DR4. Derived files: `data/known_v.parquet` (V-envelope
  known-family flags), `data/gaia_params.parquet` (spectral slope, band and SNR), and
  `data/classes.parquet` (C / D / S / X / V / Sd / dark / bright).
- M2 results are in `results/m2/`: `delbo_check*.json`, `delbo_score_check.json`,
  `delbo_void_comp.json`, `void_scan.json` and `m2_recovery.json`. The LOG summarises them.

## Next step: M3, belt-wide stage A, plus completeness
1. Selection function S(H, a, class): the fraction of objects with WISE D and with a Gaia spectrum,
   relative to the proper-element catalogue.
2. `src/run_scan.py`: a job-list runner. Each class × region × inclination slab × a_w × statistic
   (border, void) is one ledger file under `results/scan/`. Six workers, caffeinate, atomic writes.
3. Stage A known-family recovery table (success: ≥ 80% of families with ≥ 50 class members and
   K > 0.1).
4. Then the stage B ghost scan with C1 nulls and the injection grid (multi-day).

## Open questions for the user
- OK to delete `data/gaia/truncated_50k/` (66 MB; superseded) and `data/gaia/chunks/` (~140 MB;
  duplicates of the merged DR4 CSVs)?
- Publishing: the public repo is pre-approved. I plan to create it after M3, when there is a
  belt-wide first result.
