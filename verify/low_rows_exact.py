"""Two small, independent all-budget certificates for d=6,7 and n>=12.

Verification is standalone Python, with no LP package. This edition is
read-only. All atoms are rebuilt
as Cartesian products and checked against the full grouped moment system.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement as multisets,product
from math import lcm
from pathlib import Path
import gzip
import json
import sys

HERE=Path(__file__).resolve().parent
CASE={
    6:('.516836','.545147','.484','.3225',None,['.355','.394','.451'],2),
    7:('.525063','.554793','.4761','.2721','.4291',['.325','.355','.419','.455'],1),
}


def kappa(d,b):
    return (d*b-2)**2/(2*d*(d-3))


def slope(d,b):
    return (d*b-2)/(d-3)


def q(d,b):
    return 2*b-1-kappa(d,b)


def guard(d):
    a,h,t,l,r,grid,num=CASE[d]
    a,h,t,l=map(F,(a,h,t,l))
    r=t if r is None else F(r)
    assert F(2,d)<a<h<1 and q(d,a)<=0<q(d,h) and 12*q(d,h)>=h
    assert 2-slope(d,h)>F(1,12)
    assert F(1,d)/a<=l<r<=F(2*(d-2),d*(d-1))/h and r<=t<F(1,2)
    # Positive lower bound on T*(2*(1-b) + kappa*(1-d/(2n))) - (1-b).
    # Use q=b/n on the physical curve and clear a positive factor 1/b.
    def block(x,y,depth):
        upper=max(q(d,y),0)
        if x*((1-upper)*t+x-1)>t*kappa(d,y)*upper*d/2:return 1
        assert depth<24
        return block(x,(x+y)/2,depth+1)+block((x+y)/2,y,depth+1)
    count=block(a,h,0)
    bs=[a+(h-a)*i/num for i in range(num+1)]
    params=[(x,kappa(d,x)) for x in (a,h)]
    for x,y in zip(bs,bs[1:]):
        v=(x+y)/2
        k=kappa(d,x)+(v-x)*slope(d,x)
        assert k==kappa(d,y)+(v-y)*slope(d,y)
        params.append((v,k))
    print('PASS parameters',d,'cap',t,'central',l,r,'intervals',count,flush=True)
    return params,[F(0),*map(F,grid),t],l,r


def hull(grid):
    assert grid and all(0<=a<b<F(1,2) for a,b in zip(grid,grid[1:]))
    f=lambda x:x/(1-2*x)
    rows=[(grid[0],f(grid[0]))]
    for a,b in zip(grid,grid[1:]):
        x=(a+b-4*a*b)/(2*(1-a-b))
        y=(a+b)/(2*(1-a-b))
        assert a<x<b and all(y==f(t)+(x-t)/(1-2*t)**2 for t in (a,b))
        rows.append((x,y))
    rows.append((grid[-1],f(grid[-1])))
    return rows


def profiles(d,grid,l,r):
    tail=hull(grid)[1:]
    marks=hull([x for x in grid if x<l]+[l])[1:]
    if r<grid[-1]:marks+=hull([r]+[x for x in grid if x>r])
    assert tail[0][0]==tail[0][1] and marks[0][0]==marks[0][1]
    return sorted({tuple(sorted((x,)+v)) for x in marks for v in multisets(tail,d-1)})


def pairs(k):
    return [(i,j) for i in range(len(k)) for j in range(i,len(k)) if i<j or k[i]>1]


@lru_cache(None)
def matrix(k):
    def column(v):
        y=[1,*v]
        y.extend(v[i]*(v[j]-(i==j)) for i,j in pairs(k))
        return y
    return tuple(zip(*(column(v) for v in product(*(range(h+1) for h in k))),strict=True))


def systems(d):
    params,g,l,r=guard(d)
    for v in profiles(d,g,l,r):
        groups=Counter(v)
        k=tuple(groups.values())
        ts,fs=zip(*groups,strict=True)
        assert sum(k)==d
        for b,c in params:
            target=[F(1)]
            target.extend(m*(b*t+c*(f-t)/2) for m,t,f in zip(k,ts,fs,strict=True))
            target.extend(k[i]*(k[j]-(i==j))*c*(ts[i]*fs[j]+ts[j]*fs[i])/2
                          for i,j in pairs(k))
            q0=lcm(*(r.denominator for r in target))
            yield k,[int(r*q0) for r in target],(v,b,c)


def check_line(A,y,line):
    den,weights=json.loads(line)
    assert type(den)==int and den>0 and weights
    assert all(type(w)==type(i)==int and w>0 and 0<=i<len(A[0]) for i,w in weights)
    assert y[0]>0 and len(A)==len(y)
    assert all(y[0]*sum(row[i]*w for i,w in weights)==den*t
               for row,t in zip(A,y,strict=True))
    return len(weights)


def path(d):
    return HERE/'laws'/f'low_exact_d{d}_n12_to_inf_1.jsonl.gz'


def replay(d):
    p=path(d)
    count=hits=0
    with gzip.open(p,'rb') as f:
        for k,y,_ in systems(d):
            hits+=check_line(matrix(k),y,f.readline())
            count+=1
        assert not f.read()
    print('PASS low row',d,'n>=12','laws',count,'atoms',hits,'bytes',p.stat().st_size,
          'sha256',sha256(p.read_bytes()).hexdigest(),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    assert sys.argv[1]=='check'
    for d in list(map(int,sys.argv[2:])) or CASE:

        replay(d)

