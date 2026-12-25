"""Record exchange certificates extending the original 4th finite core table.

The only search-time floating calculation chooses a candidate branch h.
All branch eligibility tests, core checks and profile bounds are exact.
"""
from collections import Counter
from csv import reader, writer
from fractions import Fraction as F
from pathlib import Path

from finite_bridge_geometry import (I, UNIT, X_interval, choose, lower,
    candidates, core, load_bands)
from universal_geom_guard import Guard


HEADER = ('d','n','h','core','m','left','right')


def base():
    out = {}
    for d,l,r in load_bands('finite_bridge_anchor.csv'):
        out.setdefault(d,[]).append((l,r))
    return out


def allowed(d,n,old):
    return not any(l<=n and (r is None or n<=r) for l,r in old.get(d,()))


def cell(d,n,h,index,stats=None,guard=Guard):
    if not (4 <= h < n and 2*h <= d):
        return None
    X = X_interval(d,h,F(1,n))
    # Compare X to the regular branch with the exact radical numerator.
    D = d-2*h+1
    U = h*(2*n*(d-h)-D)-2*(h-1)*n*(d+1-n)
    if U<0 or U*U<h*D*(4*n*(d-h)*(n-h)+h*D):
        return None
    X = I.raw(max(X.lo,(d+1-n)*UNIT),X.hi)
    if not (X<d and 2*X>d+X/n):
        return None
    k = 1+(d-1)/(1+X/n)
    if not (k<=n and k>=2*h-1):
        return None
    J = ((d-h)*X-(h-1)*h)/(h*(d-h)-(h-1)*X)
    ans = core(d,n,h,k,J,index)
    if ans is None:
        return None
    z = lower(1-X/(d+X/n))
    g = guard(d,n,X)
    if g.certify(z) != 'exchange':
        return None
    if stats is not None:
        stats.update(g.stats)
    return (d,n,h,*ans)


def find(d0,d1,path):
    old,index = base(),candidates()
    stats = Counter()
    data = []
    for d in range(d0,d1+1):
        before = len(data)
        # The larger block only searches near the onset. The reader
        # rechecks every recorded budget independently of this window.
        upper_n = 3*d if d<=140 else int(3*d**(2/3))+2
        for n in range(12,upper_n+1):
            if not allowed(d,n,old):
                continue
            row = cell(d,n,choose(d,n),index,stats)
            if row:
                data.append(row)
        if d%10 == 0 or d == d1:
            print(d,'added',len(data)-before,'total',len(data),flush=True)
    with Path(path).open('x',newline='',encoding='ascii') as f:
        w = writer(f,lineterminator='\n')
        w.writerow(HEADER)
        w.writerows(data)
    print(dict(stats))


def verify(path):
    old,index = base(),candidates()
    stats = Counter()
    tag = Counter()
    seen = set()
    with Path(path).open(encoding='ascii') as f:
        rows = reader(f)
        assert tuple(next(rows))==HEADER
        for d,n,h,mode,m,left,right in rows:
            d,n,h,m=map(int,(d,n,h,m))
            assert (d,n) not in seen and allowed(d,n,old)
            assert cell(d,n,h,index,stats)==(d,n,h,mode,m,F(left),F(right))
            tag[mode] += 1
            seen.add((d,n))
    print('PASS',len(seen),'new budget cells against finite_bridge_anchor.csv')
    print('dimensions',len({d for d,n in seen}),'core',dict(tag))
    print(dict(stats))
    for d in (32,35,40,50,55,64,68,80,90,100,120,140,150,180,200,300,400,512):
        vals = sorted(n for x,n in seen if x==d)
        if vals:
            print('d',d,'n',*vals)


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    a=sys.argv
    if a[1]=='find':
        find(int(a[2]),int(a[3]),a[4])
    elif a[1]=='check':
        verify(a[2])
    else:
        raise ValueError('find or check')
