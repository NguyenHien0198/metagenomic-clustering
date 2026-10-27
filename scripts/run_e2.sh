#!/usr/bin/env bash
# E2 tren du lieu that (docs/analysis_plan.md §6): LOCO (lasso + RF), trong-cohort, tong hop. Co checkpoint.
# Chay (tach khoi phien lam viec): bash scripts/run_e2.sh > logs/e2.log 2>&1
set -u
cd "$(dirname "$0")/.."
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
log "E2 start"
uv run python scripts/07_e2_diagnostic.py loco --jobs 10 > logs/e2_loco.log 2>&1 && log "loco done" || log "loco FAILED"
uv run python scripts/07_e2_diagnostic.py within --jobs 18 > logs/e2_within.log 2>&1 && log "within done" || log "within FAILED"
uv run python scripts/07_e2_diagnostic.py summary > logs/e2_summary.log 2>&1 && log "summary done" || log "summary FAILED"
log "E2 done"
