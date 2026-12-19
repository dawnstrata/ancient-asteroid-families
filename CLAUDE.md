# Ancient ("ghost") asteroid families — composition-split belt-wide V-shape search

**After any pause, sleep or context compaction: re-read this file, `STATUS.md` and `docs/IDEAS.md` (the ideas roadmap; update its status lines) before doing anything else.**

## Goal
Search the whole main belt for old, dispersed asteroid families via their Yarkovsky V shape
(1/D vs proper a), split by composition (Gaia DR3 spectra + WISE albedo + SDSS colours).
Science questions:
1. Born big (~100 km, streaming instability) vs grown from small bodies — size distribution of
   surviving primordial (non-family) bodies.
2. How many ancient families survive, and how old are the oldest (bears on early belt depletion).

## Hard constraints
- Disk: ~21 GB free on 2026-12-19 (less than the 29 GB the brief assumed). Keep data < ~2 GB;
  ask the user before any download > ~2 GB. Never delete anything without asking + giving sizes.
- Credit "Craig Walton", ORCID 0000-0003-2659-644X. Commits: dawnstrata no-reply email
  (44843735+dawnstrata@users.noreply.github.com, already set in local git config).
- Never put the user's personal email in repo, commits, queries, User-Agent or metadata.
- No third-party copyrighted text/figures in the repo.
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Python: project-local `.venv/bin/python` only (3.11).
- Sober claims. Explicit controls (size shuffle within class, mirrored a-axis), injection tests,
  blind recovery of known families, honest nulls.
- Do NOT touch `~/Desktop/Science/itf_linking/` (sibling project, no shared code).
- Publishing progress/nulls to github.com/dawnstrata/ancient-asteroid-families is pre-approved
  (once there is a plan + first results).

## Long-job rules
- Every long job: resumable from a ledger in `ledger/`, launched as `caffeinate -i .venv/bin/python ...`,
  logging to `logs/`, safe to kill at any moment (atomic writes: tmp file + rename).
- External services are flaky: retry with exponential backoff.

## Current phase
**All planned analyses done 2026-12-19 (scan, injections, limits, Delbo tests, 3.117 au = Themis halo, Q1 limits, figures); public at github.com/dawnstrata/ancient-asteroid-families.** Next options in STATUS.md.
Phases: 0 anchors · 1 literature + plan + feasibility · 2 data assembly + composition classes ·
3 full V-scan + controls + injections · 4 validation/interpretation · 5 write-up + public repo.

## Files
- `PLAN.md` — full plan (data, classes, filter, completeness, controls, injections, milestones).
- `STATUS.md` — what's running (PIDs, logs), ledger position, next step, open questions. Overwrite at milestones.
- `LOG.md` — append-only dated decisions/results.
- `docs/IDEAS.md` — ideas roadmap (7 ideas + follow-ups) with status; revisit regularly.
- `docs/LITERATURE.md` — prior work, tagged [confirmed]/[recalled].
- `src/` — code (`fetch_*.py` data, `vshape.py` matched filter, `feasibility.py`).
- `data/` (git-ignored raw), `results/`, `logs/` (git-ignored), `ledger/`.
