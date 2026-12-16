#!/bin/bash
# Compare with the old exact single-place algorithm and one full variety count.
set -euo pipefail
mkdir -p work
sed '/^\/\/ Part 5\./,$d' oscar_artin_census.m > work/defs.m
sed -n '70p;102p;258p;534p;1979p;3344p;5528p;5723p' supersingular_rows.csv >work/reg.in
: >work/reg.csv
: >work/ref.csv
magma -b first:=69 last:=69 infile:=supersingular_rows.csv outfile:=work/ref.csv errfile:=work/ref.err oscar_artin_census.m </dev/null
magma -b infile:=work/reg.in outfile:=work/reg.csv general.m </dev/null
python3 - <<'PY'
import csv
def read(file):
    with open(file) as f:
        return {r[0]:r[:7] for r in csv.reader(f)}
reference=read("split.csv")|read("work/ref.csv")
new=read("work/reg.csv")
assert len(new)==8 and new.keys()==read("work/reg.in").keys()
for k,r in new.items():
    assert reference[k]==r, (r,reference[k])
print("All 8 agree on Frobenius order, sigma, sections, bound, chain and check.")
PY
