#!/usr/bin/env bash
# Thi nghiem 0 ban dang ky (docs/analysis_plan.md §6): chay toan bo, co the chay lai de tiep tuc.
#   1. cho template (R/07_fit_template.R) -> 2. sinh 50 lan lap x 11 kich ban cho n = 650 va 1.300
#   3. AE-16/PCA-16 + GMM, k-means (Python)  4. PAM-JSD, DMM (R)
# Moi buoc bo qua phan da xong (checkpoint), nen chay lai sau khi bi ngat se tiep tuc.
# Chay (tach khoi phien lam viec): bash scripts/run_e0_registered.sh > logs/e0_registered.log 2>&1
set -u
cd "$(dirname "$0")/.."
RSCRIPT="${RSCRIPT:-/c/Program Files/R/R-4.6.1/bin/x64/Rscript.exe}"
UV="${UV:-uv}"
JOBS="${JOBS:-18}"
N_REP=50
TEMPLATE=data/sim_registered/template_crc_controls.rds
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

until [ -f "$TEMPLATE" ]; do sleep 60; done
log "template found"

for N in 650 1300; do
  DIR=data/sim_registered/n$N
  if [ "$(ls $DIR/*_truth.csv 2>/dev/null | wc -l)" -lt $((N_REP * 11)) ]; then
    log "simulating n=$N"
    for START in 1 11 21 31 41; do        # 5 tien trinh x 10 lan lap
      "$RSCRIPT" R/03_simulate_e0.R 10 $N "$TEMPLATE" $DIR $START > logs/e0_sim_n${N}_$START.log 2>&1 &
    done
    wait
  fi
  log "n=$N: $(ls $DIR/*_truth.csv | wc -l) datasets"
done

for N in 650 1300; do
  log "python methods n=$N"
  "$UV" run python scripts/04_e0_calibration.py --registered --sim-dir data/sim_registered/n$N \
      --out-suffix _registered_n$N --jobs $JOBS > logs/e0_python_n$N.log 2>&1 || log "python n=$N FAILED"
done

for N in 650 1300; do
  log "classical methods n=$N"
  DMM_PS=5; [ $N = 1300 ] && DMM_PS=0     # n = 1.300: bo PS phu cua DMM (khong thuoc ket qua dang ky) de rut ngan
  "$RSCRIPT" R/04_e0_classical.R $JOBS 50 "*.csv.gz" data/sim_registered/n$N registered_n$N 8 $DMM_PS \
      > logs/e0_classical_n$N.log 2>&1 || log "classical n=$N FAILED"
done
log "E0 registered: done"
