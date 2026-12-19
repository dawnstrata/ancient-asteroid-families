# STATUS — 2026-12-19 (Phase 1 complete; waiting for user OK on PLAN.md)

## Running
- `src/fetch_data.py gaia_dr4_source gaia_dr4_spectra` under caffeinate. PID is in
  `ledger/fetch_gaia.pid`; log is `logs/fetch_gaia.log`.
  - Chunked by number_mp, one ledger file per chunk in `data/gaia/chunks/`. The Gaia archive caps each
    result at 50,000 rows.
  - The archive is dropping TLS connections intermittently; retries with backoff cover this.
  - Safe to kill. To resume, rerun the same command: finished chunks are skipped and pending async
    jobs resume from `ledger/*.job`.
- Nothing else is running.

## Ledger position
- Downloaded:
  - Proper25 (proper elements plus 335 family memberships);
  - AstDyS `all.famrec`;
  - SBDB diameters (135,476 rows).
- Built `data/merged.parquet` with 1,249,051 rows, of which 125,713 have D/pV. Gaia DR4 taxonomy is
  still partial; rebuild with `src/catalog.py` once the Gaia fetch finishes.
- Feasibility test done: `logs/feasibility.log`, `results/feasibility/`.
- Set aside: `data/gaia/truncated_50k/` (66 MB). These are first-attempt Gaia files truncated at
  50,000 rows, superseded by the chunked fetch. They can be deleted, but only once the user OKs it.

## Next step
1. The user reviews PLAN.md (see §11 for open questions).
2. After the OK:
   - **M1:** rebuild the merged catalogue with full DR4; define composition classes; build the
     selection function.
   - **M2:** filter v2 (structured null, ridge rejection, V-envelope family removal), aiming to
     recover Delbo 2017 and Ferrone 2023 blind.

## Open questions for the user
- Whether to include Tier C (H-only, 1.25 M objects).
- Optional hand downloads: SDSS MOC4 and NEOWISE from PDS SBN (behind a Cloudflare check), and the
  Delbo 2017 full text for its slope convention.
- OK to delete `data/gaia/truncated_50k/` (66 MB)?
- OK to create the public repo once M2 has first results?
