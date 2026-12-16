"""Schedule exact Magma batches. Only the Python I/O and validation run here."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import Counter
import argparse, csv, os, subprocess, time

base=Path('work/general')
base.mkdir(exist_ok=True,parents=True)
header='key,m,sigma,sections,bound,chain,check'
details=header+',length,orbits,weight'
def table(path):
    rows={}
    with open(path) as f:
        for k,*rest in csv.reader(f):
            if k=='key': continue
            assert k not in rows and rest
            rows[k]=[k,*rest]
    return rows

inputs=table('supersingular_rows.csv')
old=table('split.csv')
assert len(inputs)==7922 and len(old)==2480 and old.keys()<=inputs.keys()
todo=[k for k in inputs if k not in old]
def save(path,head,rows):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w') as f:
        print(head,file=f)
        for k in inputs:
            if k in rows: print(','.join(rows[k]),file=f)
    os.replace(tmp,path)

def validate(row):
    assert len(row)==10 and row[6]=='ok' and row[0] in inputs
    m,s,n,b=map(int,row[1:5])
    length,orbs,wt=map(int,row[7:])
    assert m>0 and 1<=s<=min(b,10) and row[5] in ('',row[2])
    assert 0<=orbs<=n<=length and n<=m*orbs and n<=wt

def batch(keys,stage):
    # Periodic restarts bound memory use. The output of a failed process is
    # retained up to the last complete line. Missing keys get their own retry.
    name=base/(stage+'-'+keys[0])
    inp=name.with_suffix('.in')
    out=name.with_suffix('.csv')
    log=name.with_suffix('.log')
    inp.write_text(''.join(','.join(inputs[k])+'\n' for k in keys))
    out.write_text('')
    args=['magma','-b','infile:='+str(inp),'outfile:='+str(out),'general.m']
    if stage=='retry': args.insert(-1,'offset:=1701')
    with log.open('w') as f:
        try:
            subprocess.run(args,stdin=subprocess.DEVNULL,stdout=f,stderr=subprocess.STDOUT,
                           timeout=900 if stage=='retry' else 420)
        except subprocess.TimeoutExpired:
            print('timeout',log,flush=True)
    rows={}
    for line in out.read_text().splitlines(keepends=True):
        if not line.endswith('\n'): continue
        row=line.strip().split(',')
        validate(row)
        assert row[0] in keys and row[0] not in rows
        rows[row[0]]=row
    if len(rows)!=len(keys): print('incomplete',log,sorted(set(keys)-rows.keys()),flush=True)
    return rows

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--pilot',action='store_true')
    p.add_argument('--merge-only',action='store_true')
    opt=p.parse_args()
    src=Path('oscar_artin_census.m').read_text()
    Path('work/defs.m').write_text(src.split('// Part 5.')[0])
    dest=Path('general.csv')
    rows=table(dest) if dest.exists() else {}
    assert rows.keys()<=set(todo)
    for r in rows.values(): validate(r)
    if opt.pilot:
        # 1-based data rows. Includes I9*, III* + IV, several bad places,
        # I18 + I2 + conjugate I2s, and an I2 place of degree 11.
        target=[list(inputs)[i-1] for i in [69,73,103,157,169,265,293,2037,2124,2217,2617,2680]]
        assert set(target)<=set(todo)
    else: target=todo
    if not opt.merge_only:
        start=time.monotonic()
        with ThreadPoolExecutor(max_workers=opt.workers) as pool:
            for stage,size in [('main',3 if opt.pilot else 12),('retry',1)]:
                missing=[k for k in target if k not in rows]
                jobs=[pool.submit(batch,missing[i:i+size],stage) for i in range(0,len(missing),size)]
                for future in as_completed(jobs):
                    new=future.result()
                    assert not rows.keys() & new.keys()
                    rows.update(new)
                    save(dest,details,rows)
                    print(len(rows),'of',len(todo),'extension rows saved;',round(time.monotonic()-start),'s',flush=True)
    union={**old,**{k:v[:7] for k,v in rows.items()}}
    save(Path('combined.csv'),header,union)
    checks=0
    for file in sorted(Path('../census_f2/out/artin').glob('artin_[0-9]*.csv')):
        for k,r in table(file).items():
            if k in union:
                assert r[:7]==union[k],(r,union[k])
                checks+=1
    print('original variety agreements',checks)
    for label,data in [('new',rows),('combined',union)]:
        print(label,len(data),'sigma',sorted(Counter(int(r[2]) for r in data.values()).items()))
    gaps=[k for k in target if k not in union]
    if gaps: raise SystemExit('Missing '+str(len(gaps))+' including '+str(gaps[:20]))
    if not opt.pilot: assert union.keys()==inputs.keys()
if __name__=='__main__': main()
