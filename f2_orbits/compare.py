"""Join two calculations by key. Read complete, flushed rows from a running census."""
import csv, gzip
from pathlib import Path
from collections import Counter

sibling=Path('../census_f2/out')
with gzip.open('elliptic.csv.gz','rt') as own, gzip.open(sibling/'census_automorphisms.csv.gz','rt') as ref:
    records={row['key']:(row['small_group'],row['orbit_size']) for row in csv.DictReader(ref)}
    for row in csv.DictReader(own):
        assert records.pop(row['key'])==(row['small_group'],row['normalized_orbit'])
    assert not records
    print('All elliptic group IDs and normalized orbit sizes match.')
with open('split.csv') as f:
    rows={row['key']:row for row in csv.DictReader(f)}
with open('supersingular_rows.csv') as f:
    inputs=[r['key'] for r in csv.DictReader(f)]
assert set(rows)<=set(inputs)
print(len(rows),'split results',Counter(r['sigma'] for r in rows.values()))
if Path("general.csv").exists():
    with open("general.csv") as f:
        for r in csv.DictReader(f):
            k=r['key']
            assert k not in rows and r['check']=='ok'
            rows[k]={field:r[field] for field in ('key','m','sigma','sections','bound','chain','check')}
    assert set(rows)<=set(inputs)
matches=0
for path in sorted((sibling/'artin').glob('artin_[0-9]*.csv')):
    with path.open() as f:
        for r in csv.DictReader(f):
            if not r['seconds']: continue
            assert r['check']=='ok', r
            key=r['key']
            del r['seconds']
            if key in rows:
                assert rows[key]==r, (r,rows[key])
                matches+=1
            else:
                rows[key]=r
print(matches,'agreements;',len(rows),'combined;',len(inputs)-len(rows),'outstanding.')
with open('combined.csv','w') as out:
    w=csv.DictWriter(out,fieldnames=['key','m','sigma','sections','bound','chain','check'],lineterminator='\n')
    w.writeheader()
    for key in inputs:
        if key in rows: w.writerow(rows[key])
