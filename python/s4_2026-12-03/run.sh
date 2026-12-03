#!/bin/bash
# 2026-12-03 (user: COND's water curve in the ice region deviates; "use ports from PERID for this region", then "go ahead with all three steps").
# S4 = ATHAD_PERID step 4's settings on ATHAD_COND, 500 it from scratch, 24 threads. bin = the build of the port (python/port_2026-12-03/bin_new,
# byte check there: unset 16 / 16 against 3e7ae19). Config = cli/config_cond.xml with output out/, nm 500, checkpoint 50, diagnostic_stride 20,
# no restart dumps, no panorama.
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
X="ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1"
( cd $S/S4 && date +%s > start && $U ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1 ATM_PROGNOSTIC_T=0 OMP_NUM_THREADS=24 $X $S/bin config.xml > run.log 2>&1; echo $? > exit; date +%s > end )
echo "S4 exit=$(cat $S/S4/exit), $(( $(cat $S/S4/end) - $(cat $S/S4/start) )) s, NaN lines $(grep -ciE '\bnan\b' $S/S4/run.log)"
