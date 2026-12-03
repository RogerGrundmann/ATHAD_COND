#!/bin/bash
# Port of ATM_MOIST_SMOOTH (+ conserving meridional pass), ATM_C/CLOUD/ICE_NO_MERID and ATM_RK_MOIST_BASE from ATHAD_PERID
# (80d6fb7, 998025d, 965a2f6, 965ab8e, a41a5f5, 60bb517), 2026-12-03. Byte check, 2 it from scratch, 4 threads, every writer at 2
# (config of port_2026-12-02). bc_old = COND HEAD 3e7ae19 binary; bc_off = new binary unset (must equal bc_old);
# bc_on = new binary with S4's knobs (control: must differ).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
ON="ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1"
( cd $S/bc_old && $U OMP_NUM_THREADS=4 $S/bin_old config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_off && $U OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_on  && $U $ON OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
wait
for n in bc_off bc_on; do same=0; tot=0
  for f in $S/bc_old/out/*; do [ -f "$f" ] || continue; tot=$((tot+1)); cmp -s "$f" "$S/$n/out/$(basename "$f")" && same=$((same+1)); done
  echo "$n against bc_old: $same / $tot identical ($(ls $S/$n/out | wc -l) files in $n)"; done
echo "exits: $(for d in bc_old bc_off bc_on; do echo -n "$d=$(cat $S/$d/exit) "; done)"
echo "NaN lines: $(for d in bc_old bc_off bc_on; do echo -n "$d=$(grep -ciE '\bnan\b' $S/$d/run.log) "; done)"
