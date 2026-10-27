#!/usr/bin/env bash
# Phan tich tham do §9 (H1 robustness). Co checkpoint.
# Chay: bash scripts/run_exploratory.sh > logs/exploratory.log 2>&1
set -u
cd "$(dirname "$0")/.."
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
log "exploratory start"
uv run python scripts/12_exploratory_h1.py run --jobs 16 > logs/exploratory_h1.log 2>&1 && log "h1 done" || log "h1 FAILED"
log "exploratory done"
