#!/bin/bash
# 2026-12-03: TR = CP with ATM_SAT_TRACE on levels 33 / 34 (equator, k = 0, the trace's fixed column) and the cloud probe on
# the k-mean of levels 30-37: the Newton loop of SaturationAdjustment for the two cells that sit subsaturated with cloud.
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
X="ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1"
PR="ATM_SAT_TRACE=1 ATM_SAT_TRACE_I1=33 ATM_SAT_TRACE_I2=34 ATM_CLOUD_PROBE=1 ATM_CLOUD_PROBE_I=30"
( cd $S/TR && date +%s > start && $U ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1 ATM_PROGNOSTIC_T=0 OMP_NUM_THREADS=24 $X $PR ../../s4_2026-12-03/bin config.xml > run.log 2>&1; echo $? > exit; date +%s > end )
echo "TR exit=$(cat $S/TR/exit), $(( $(cat $S/TR/end) - $(cat $S/TR/start) )) s, NaN lines $(grep -ciE '\bnan\b' $S/TR/run.log)"
