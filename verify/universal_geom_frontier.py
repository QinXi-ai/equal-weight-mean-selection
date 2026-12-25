"""Fourth independent cell list, including whole-water regular-simplex cells.

Each record is d,n,h,core,m,left,right. For the 'whole' method h=0
means the regular simplex branch. A positive h specifies the adjacent
root with that h. The remaining three fields are then blank.
"""
from collections import Counter
from csv import reader,writer
from fractions import Fraction as F
from pathlib import Path

from finite_bridge_geometry import I,UNIT,X_interval,choose
from universal_geom_cells import HEADER,allowed,cell,candidates
from universal_geom_center_cells import previous
from universal_geom_min_guard import Guard


def old_cells():
    old = previous()
    with Path('universal_geom_center_cells1.csv').open(encoding='ascii') as f:
        rows = reader(f)
        assert tuple(next(rows))==HEADER
        for d,n,*_ in rows:
            old.setdefault(int(d),[]).append((int(n),int(n)))
    return old


def covered_onset(d,n):
    q = 10*d-15*n-10
    return n>=10 and q>=0 and q*q*n >= (5*n*n+24*n+200)**2


def branch(d,n,h):
    if h==0:
        if not 1<n<=d//2:
            return None
        X=I(d+1-n)
    else:
        if not 2<=h<n or 2*h>d:
            return None
        D=d-2*h+1
        U=h*(2*n*(d-h)-D)-2*(h-1)*n*(d+1-n)
        if U<0 or U*U<h*D*(4*n*(d-h)*(n-h)+h*D):
            return None
        z=X_interval(d,h,F(1,n))
        X=I.raw(max(z.lo,(d+1-n)*UNIT),z.hi)
    if not (X<d and 2*X>d+X/n):
        return None
    return X


def whole(d,n,h,stats):
    X=branch(d,n,h)
    if X is None:
        return False
    g=Guard(d,n,X)
    if not (g.split and g.whole()):
        return False
    stats.update(g.stats)
    return True


def search(d0,d1,path):
    old,index = old_cells(),candidates()
    data,stats = [],Counter()
    for d in range(d0,d1+1):
        before = len(data)
        for n in range(12,int(3*d**(2/3))+3):
            if covered_onset(d,n) or not allowed(d,n,old):
                continue
            h = choose(d,n)
            if h>=n:
                h = 0
            if whole(d,n,h,stats):
                data.append((d,n,h,'whole','','',''))
                continue
            if h:
                row = cell(d,n,h,index,stats,guard=Guard)
                if row:
                    data.append(row)
        if d%10==0 or d==d1:
            print('d',d,'new',len(data)-before,'total',len(data),flush=True)
    with Path(path).open('x',newline='',encoding='ascii') as f:
        w=writer(f,lineterminator='\n')
        w.writerow(HEADER)
        w.writerows(data)
    print('methods',dict(Counter(row[3] for row in data)),dict(stats))


def verify(path):
    old,index = old_cells(),candidates()
    seen,stats,methods = set(),Counter(),Counter()
    with Path(path).open(encoding='ascii') as f:
        rows=reader(f)
        assert tuple(next(rows))==HEADER
        for d,n,h,tag,m,l,r in rows:
            d,n,h=map(int,(d,n,h))
            assert (d,n) not in seen and allowed(d,n,old) and not covered_onset(d,n)
            if tag=='whole':
                assert m==l==r=='' and whole(d,n,h,stats)
            else:
                assert tag in ('base','switch')
                assert cell(d,n,h,index,stats,guard=Guard)==(d,n,h,tag,int(m),F(l),F(r))
            methods[tag]+=1
            seen.add((d,n))
    print('PASS',len(seen),'additional cells, dimensions',len({d for d,n in seen}))
    print('methods',dict(methods),'stats',dict(stats))
    for d in (32,35,40,50,55,64,68,80,90,100,120,140,150,180,200,300,400,512):
        ns=sorted(n for x,n in seen if x==d)
        if ns:
            print('d',d,'n',*ns)


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    a=sys.argv
    if a[1]=='find':
        search(int(a[2]),int(a[3]),a[4])
    elif a[1]=='check':
        verify(a[2])
    else:
        raise ValueError('find or check')
