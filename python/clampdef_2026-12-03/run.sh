#!/bin/bash
# ATM_SAT_CLAMP_PHASE default 0 -> 1 (2026-12-03, the user's instruction). Byte check, 2 it from scratch, 4 threads, every writer at 2.
# bc_old = binary of the previous HEAD (switch default 0), unset; bc_zero = new binary with ATM_SAT_CLAMP_PHASE=0 (must equal bc_old);
# bc_def = new binary unset, i.e. the new default (control).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
( cd $S/bc_old  && $U OMP_NUM_THREADS=4 $S/bin_old config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_zero && $U ATM_SAT_CLAMP_PHASE=0 OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_def  && $U OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
wait
for n in bc_zero bc_def; do same=0; tot=0
  for f in $S/bc_old/out/*; do [ -f "$f" ] || continue; tot=$((tot+1)); cmp -s "$f" "$S/$n/out/$(basename "$f")" && same=$((same+1)); done
  echo "$n against bc_old: $same / $tot identical"; done
echo "exits: $(for d in bc_old bc_zero bc_def; do echo -n "$d=$(cat $S/$d/exit) "; done)  NaN: $(for d in bc_old bc_zero bc_def; do echo -n "$(grep -ciE '\bnan\b' $S/$d/run.log) "; done)"
