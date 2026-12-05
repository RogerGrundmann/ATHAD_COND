#!/bin/bash
# ATM_RK_TRUE made the default (2026-12-05, the user: "make it default in all three"). 2 it from scratch, 4 threads, every writer at 2.
# flip_def = bin_flip unset, must equal on4 (bin_new with ATM_RK_TRUE=1); flip_zero = bin_flip with ATM_RK_TRUE=0, must equal bc_old (HEAD).
S=$(dirname "$(readlink -f "$0")")
while [ ! -f $S/on4/exit ] || [ ! -f $S/bc_old/exit ]; do sleep 20; done
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
( cd $S/flip_def && $U OMP_NUM_THREADS=4 $S/bin_flip config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/flip_zero && $U OMP_NUM_THREADS=4 ATM_RK_TRUE=0 $S/bin_flip config.xml > run.log 2>&1; echo $? > exit ) &
wait
cmpd() { same=0; tot=0; diffs=""; for f in $S/$1/out/*; do [ -f "$f" ] || continue; tot=$((tot+1)); if cmp -s "$f" "$S/$2/out/$(basename "$f")"; then same=$((same+1)); else diffs="$diffs $(basename "$f")"; fi; done; echo "$2 against $1: $same / $tot identical;$diffs"; }
cmpd on4 flip_def; cmpd bc_old flip_zero
echo "exits $(cat $S/flip_def/exit) $(cat $S/flip_zero/exit)  NaN $(grep -ciE '\bnan\b' $S/flip_def/run.log)"
