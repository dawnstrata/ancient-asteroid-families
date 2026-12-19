#!/bin/zsh
# Chain: wait for stage A -> stage B -> candidates -> injection grid. Each step is resumable;
# rerunning this script after a kill simply resumes (finished jobs are skipped).
cd "$(dirname "$0")/.."
PY=.venv/bin/python
if [ -f ledger/scan_A.pid ]; then while kill -0 $(cat ledger/scan_A.pid) 2>/dev/null; do sleep 60; done; fi
$PY -W ignore src/run_scan.py --stage A --nn 200 --workers 6 >> logs/scan_A.log 2>&1   # no-op if complete
$PY -W ignore src/recovery_table.py > logs/recovery_table_A.log 2>&1
$PY -W ignore src/run_scan.py --stage B --nn 200 --workers 6 >> logs/scan_B.log 2>&1
$PY -W ignore src/candidates.py --nnull 20 --workers 6 >> logs/candidates_B.log 2>&1
$PY -W ignore src/inject_grid.py --reps 20 --workers 6 >> logs/inject.log 2>&1
echo "$(date '+%F %T') chain finished" >> logs/chain.log
