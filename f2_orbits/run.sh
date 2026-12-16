#!/bin/bash
set -euo pipefail
mkdir -p work
export LC_ALL=C
seq 1 88 | xargs -P "${WORKERS:-3}" -n1 bash -ec '
  magma -b first:="$1" last:="$1" outfile:="work/$1.csv" run.m </dev/null > "work/$1.log"
  grep -q "^FINISHED" "work/$1.log" && ! grep -Ei "error|assertion failed" "work/$1.log" || { cat "work/$1.log"; exit 255; }
  grep "^prefix" "work/$1.log"
' _
(head -1 work/1.csv; for i in $(seq 1 88); do tail -n+2 "work/$i.csv"; done) > work/raw.csv
