"""I/O and consistency checks on Magma output. Run with the pinned census.csv.zip."""
import collections, csv, gzip, hashlib, io, sys, zipfile
from pathlib import Path
src = Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest() == 'e96089aec428428c0062d0872bea03ffff575d882a34537c56e27384150d945b'
with zipfile.ZipFile(src) as archive:
    data=archive.read('census.csv')
assert hashlib.sha256(data).hexdigest() == '760d6cdf2aa42b974b841175eab23b95682d3330c9886ee43eda0d2283bc0832'
keys=set()
sup={}
with open('supersingular_rows.csv','w') as out:
    print('key,P2',file=out)
    for r in csv.DictReader(io.TextIOWrapper(io.BytesIO(data),encoding='ascii')):
        key=int(r['key'])
        assert key not in keys
        keys.add(key)
        if r['rho_geom']=='22':
            assert r['artin_height']=='inf'
            sup[key]=r['P2']
            print(key,r['P2'],sep=',',file=out)
assert len(keys)==1397598 and len(sup)==7922
del data
groups=collections.Counter()
base=collections.Counter()
nq=excluded=mass=classes=0
seen=set()
with open('work/raw.csv') as f, gzip.GzipFile('elliptic.csv.gz','wb',mtime=0) as out, open('candidates.csv','w') as q, open('work/excluded','w') as x:
    header=next(f)
    out.write(header.encode())
    q.write(header)
    for line in f:
        k,a,label,name,b,kern,c,n,full=line.strip().split(',')
        k=int(k)
        assert k not in seen and label.split('.')[0]==a
        seen.add(k)
        if k<2**22:
            nq+=1
            q.write(line)
        elif k in keys:
            keys.remove(k)
            groups[label,name]+=1
            base[int(c)]+=1
            mass+=int(n)
            classes+=int(c)
            out.write(line.encode())
        else:
            excluded+=1
            print(k,file=x)
assert nq==720 and not keys
print('Candidates',nq,'excluded',excluded,'normalized mass',mass,'base fixed classes',classes)
print(groups,base)
