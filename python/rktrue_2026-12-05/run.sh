#!/bin/bash
# ATM_RK_TRUE ported from ATHAD 0144e06 (2026-12-05, the user: "port the true RK4 to ATHAD_COND and ATHAD_PERID"). 2 it from scratch,
# every writer at 2. bin_old = HEAD before the port, bin_new = with it. bc_off (unset, 4 thr) must equal bc_old byte for byte;
# on4 / on8 = ATM_RK_TRUE=1 at 4 / 8 threads must equal each other; on4tr = + ATM_TRACE_PROG=1 (the 13-field path; PERID only).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
r() { ( cd $S/$1 && $U OMP_NUM_THREADS=$2 $3 $S/$4 config.xml > run.log 2>&1; echo $? > exit ); }
r bc_old 4 "" bin_old & r bc_off 4 "" bin_new & wait
r on4 4 "ATM_RK_TRUE=1" bin_new & r on8 8 "ATM_RK_TRUE=1" bin_new & wait
r on4tr 4 "ATM_RK_TRUE=1 ATM_TRACE_PROG=1" bin_new
cmpd() { same=0; tot=0; diffs=""; for f in $S/$1/out/*; do [ -f "$f" ] || continue; tot=$((tot+1)); if cmp -s "$f" "$S/$2/out/$(basename "$f")"; then same=$((same+1)); else diffs="$diffs $(basename "$f")"; fi; done; echo "$2 against $1: $same / $tot identical;$diffs"; }
cmpd bc_old bc_off; cmpd bc_old on4; cmpd on4 on8
for a in bc_old bc_off on4 on8 on4tr; do echo "$a exit $(cat $S/$a/exit) NaN $(grep -ciE '\bnan\b' $S/$a/run.log) $(grep -c 'ATM_RK_TRUE=1 --' $S/$a/run.log)"; done
