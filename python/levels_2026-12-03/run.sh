#!/bin/bash
# 2026-12-03 (user: "COND's S4 column has two levels, try to find why"). Levels 33-34 (260 / 244 K) sit at ~0.4 of saturation with
# 21-24 g/kg of condensate, frozen from it ~40 to 500. CP = S4's settings + ATM_CLOUD_PROBE (print-only) on levels 30-37, column k = 87,
# equator row; 40 it from scratch, 24 threads, binary of S4. No slices.
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
X="ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1"
PR="ATM_CLOUD_PROBE=1 ATM_CLOUD_PROBE_I=30 ATM_CLOUD_PROBE_K=87"
( cd $S/CP && date +%s > start && $U ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1 ATM_PROGNOSTIC_T=0 OMP_NUM_THREADS=24 $X $PR ../../s4_2026-12-03/bin config.xml > run.log 2>&1; echo $? > exit; date +%s > end )
echo "CP exit=$(cat $S/CP/exit), $(( $(cat $S/CP/end) - $(cat $S/CP/start) )) s, NaN lines $(grep -ciE '\bnan\b' $S/CP/run.log)"
