#!/bin/bash
# Independent original enumeration on five rows, including two sigma-1 rows.
set -euo pipefail
mkdir -p work
sed -n '1p;70p;74p;294p;2218p;2618p' supersingular_rows.csv >work/direct.in
: > work/direct.csv
: > work/direct.err
magma -b infile:=work/direct.in outfile:=work/direct.csv errfile:=work/direct.err oscar_artin_census.m </dev/null
python3 - <<'PY'
import csv
def read(file):
    with open(file) as f:
        return {r[0]:r[:7] for r in csv.reader(f) if r[0]!='key'}
reference=read('work/direct.csv')
new=read('general.csv')
assert len(reference)==5
for k,r in reference.items():
    assert new[k]==r, (r,new[k])
print("All 5 new comparisons agree with the unmodified variety script.")
PY
