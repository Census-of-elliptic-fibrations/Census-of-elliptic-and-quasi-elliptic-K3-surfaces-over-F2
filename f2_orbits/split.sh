#!/bin/bash
set -euo pipefail
mkdir -p work
sed '/^\/\/ Part 5\./,$d' oscar_artin_census.m > work/defs.m
opts=()
if test -s split.csv; then opts+=(resume:=1); fi
magma -b "${opts[@]}" split.m </dev/null | tee work/split.log
grep -q '^DONE' work/split.log
test "$(wc -l <split.csv)" = 2481
