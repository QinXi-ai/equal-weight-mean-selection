"""Additional ordinary-core cells using the centered single direction."""
from collections import Counter
from csv import reader, writer
from fractions import Fraction as F
from pathlib import Path

from universal_geom_cells import HEADER, allowed, base, candidates, cell, choose
from universal_geom_center_guard import Guard


def previous():
    old = base()
    for name in ('universal_geom_cells1.csv','universal_geom_cells2.csv'):
        with Path(name).open(encoding='ascii') as f:
            rows = reader(f)
            assert tuple(next(rows))==HEADER
            for d,n,*_ in rows:
                old.setdefault(int(d),[]).append((int(n),int(n)))
    return old


def search(d0,d1,path):
    old,index = previous(),candidates()
    data = []
    stats = Counter()
    for d in range(d0,d1+1):
        before = len(data)
        for n in range(12,int(3*d**(2/3))+3):
            if not allowed(d,n,old):
                continue
            row = cell(d,n,choose(d,n),index,stats,guard=Guard)
            if row:
                data.append(row)
        if d%10==0 or d==d1:
            print('d',d,'new',len(data)-before,'total',len(data),flush=True)
    with Path(path).open('x',encoding='ascii',newline='') as f:
        w = writer(f,lineterminator='\n')
        w.writerow(HEADER)
        w.writerows(data)
    print(dict(stats))


def verify(path):
    old,index = previous(),candidates()
    stats,cores = Counter(),Counter()
    seen = set()
    with Path(path).open(encoding='ascii') as f:
        rows = reader(f)
        assert tuple(next(rows))==HEADER
        for d,n,h,tag,m,l,r in rows:
            d,n,h,m = map(int,(d,n,h,m))
            assert (d,n) not in seen and allowed(d,n,old)
            row = cell(d,n,h,index,stats,guard=Guard)
            assert row == (d,n,h,tag,m,F(l),F(r))
            seen.add((d,n))
            cores[tag] += 1
    print('PASS',len(seen),'additional cells','dimensions',len({x for x,n in seen}))
    print('cores',dict(cores),'stats',dict(stats))
    for d in (32,35,40,50,55,64,68,80,90,100,120,140,150,180,200,300,400,512):
        ns = sorted(n for x,n in seen if d==x)
        if ns:
            print('d',d,'n',*ns)


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    a = sys.argv
    if a[1]=='find':
        search(int(a[2]),int(a[3]),a[4])
    elif a[1]=='check':
        verify(a[2])
    else:
        raise ValueError('find or check')
