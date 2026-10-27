#!/usr/bin/env bash
# LOCO for the exploratory cohort_std CRC-all AE variant (scripts/13_exploratory_loco.py).
cd "$(dirname "$0")/.."
echo "[$(date '+%F %T')] loco start"
uv run python scripts/13_exploratory_loco.py run --jobs 5 > logs/exploratory_loco_py.log 2>&1
echo "[$(date '+%F %T')] loco done"
