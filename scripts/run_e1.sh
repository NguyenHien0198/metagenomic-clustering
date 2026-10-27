#!/usr/bin/env bash
# E1 tren du lieu that (docs/analysis_plan.md §6): AE/PCA/k-means (Python) song song voi PAM/DMM (R).
# Co checkpoint: chay lai se tiep tuc phan chua xong.
# Chay (tach khoi phien lam viec): bash scripts/run_e1.sh > logs/e1.log 2>&1
set -u
cd "$(dirname "$0")/.."
RSCRIPT="${RSCRIPT:-/c/Program Files/R/R-4.6.1/bin/x64/Rscript.exe}"
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

for d in crc_all crc_patients ibd_patients; do
  [ -f data/e1/${d}_unadjusted.csv.gz ] || uv run python scripts/06_e1_existence_replication.py prepare
  [ -f data/e1/${d}_mmuphin.csv.gz ] || "$RSCRIPT" R/06_mmuphin_adjust.R data/e1/${d}_unadjusted.csv.gz \
      data/e1/${d}_metadata.csv data/e1/${d}_mmuphin.csv.gz
done

log "E1 start"
"$RSCRIPT" R/08_e1_classical.R 6 > logs/e1_classical.log 2>&1 && log "classical done" || log "classical FAILED" &
uv run python scripts/06_e1_existence_replication.py run --jobs 14 > logs/e1_python.log 2>&1 \
  && log "python done" || log "python FAILED"
wait
log "E1 done"
