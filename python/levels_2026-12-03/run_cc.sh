#!/bin/bash
# 2026-12-03: CC = CP (S4 settings, cloud probe levels 30-37 at k = 87, 40 it) with ATM_SAT_CLAMP_PHASE=1 on the new binary:
# does clampAndFade testing against the loop's target let levels 33-34 reach liquid saturation?
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
X="ATM_SAT_CLAMP_PHASE=1 ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1"
PR="ATM_CLOUD_PROBE=1 ATM_CLOUD_PROBE_I=30 ATM_CLOUD_PROBE_K=87"
( cd $S/CC && date +%s > start && $U ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1 ATM_PROGNOSTIC_T=0 OMP_NUM_THREADS=24 $X $PR ../../clamp_2026-12-03/bin_new config.xml > run.log 2>&1; echo $? > exit; date +%s > end )
echo "CC exit=$(cat $S/CC/exit), $(( $(cat $S/CC/end) - $(cat $S/CC/start) )) s, NaN lines $(grep -ciE '\bnan\b' $S/CC/run.log)"
