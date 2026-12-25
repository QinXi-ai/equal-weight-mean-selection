"""Exact, standard-library replay for the continuous cube [0,2/5]^9.
Each sparse certificate encodes a probability law on group counts. A positive
group count picks that many distinct elements uniformly in its group.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as multisets, groupby
from pathlib import Path
import json, gzip
from collections import Counter

L=F(7,24)
R=F(3,8)
U=F(2,5)
G=(F(0),F(1,5),L,F(1,3),R,U)
HERE=Path(__file__).resolve().parent
ART=HERE/'tail94_laws.jsonl.gz'

def node(t):
    return (t,t/(1-2*t))

def cross(a,b):
    d=2*(1-a-b)
    x,z=(a+b-4*a*b)/d,(a+b)/d
    assert a<x<b
    for p in [a,b]:
        assert z==(x-2*p*p)/(1-2*p)**2
    return x,z

def hull(grid):
    return [node(grid[0])]+[cross(a,b)for a,b in zip(grid,grid[1:])]+[node(grid[-1])]

@lru_cache(None)
def grouped(k,n=4):
    if not k:return ((),)
    return tuple((j,)+v for j in range(min(n,k[0])+1) for v in grouped(k[1:],n-j))

@lru_cache(None)
def features(k):
    atoms=grouped(k)
    rows=[[1]*len(atoms)]
    rows.extend([a[i]for a in atoms] for i in range(len(k)))
    for i,h in enumerate(k):
        for j in range(i,len(k)):
            if i==j and h==1:continue
            rows.append([a[i]*(a[j]-(i==j))for a in atoms])
    return tuple(map(tuple,rows))

def problem(profile,inner=False):
    k=tuple(len(list(g))for _,g in groupby(profile))
    nodes=list(dict.fromkeys(profile))
    t=[x for x,z in nodes]
    z=[s for x,s in nodes]
    if inner:
        m=[F(4,3)*x-F(1,6) for x in t]
    else:
        m=[(7*x+y)/12 for x,y in nodes]
    vals=[F(1)]+[h*u for h,u in zip(k,m)]
    for i,h in enumerate(k):
        for j in range(i,len(k)):
            if i==j and h==1:continue
            f=(t[i]+t[j])/3-F(1,6) if inner else (t[i]*z[j]+t[j]*z[i])/12
            vals.append(h*(k[j]-(i==j))*f)
    return features(k),vals

def tasks():
    for j in range(10):
        prof=tuple([node(L)]*j+[node(R)]*(9-j))
        yield 'center',prof,problem(prof,True)
    outer=hull(G)
    special=set(hull(G[:3])+hull(G[-2:]))
    # The remaining eight labels may lie anywhere in the cube.
    profiles=set()
    for v in special:
        for rest in multisets(outer,8):
            profiles.add(tuple(sorted((v,)+rest)))
    for prof in sorted(profiles):
        yield 'outer',prof,problem(prof)

def replay():
    if not __debug__:raise RuntimeError("Run without -O")
    totals=Counter()
    entries=0
    with gzip.open(ART,'rt',encoding='ascii') as f:
        for kind,profile,(A,Y) in tasks():
            line=f.readline()
            assert line
            den,pairs=json.loads(line)
            assert type(den)==int and den>0
            assert all(type(i)==type(w)==int and 0<=i<len(A[0]) and w>0 for i,w in pairs)
            for row,y in zip(A,Y):
                assert sum(row[i]*w for i,w in pairs)==den*y,(kind,profile)
            totals[kind]+=1
            entries+=len(pairs)
        assert not f.read()
    print('PASS exact grouped laws',dict(totals),'positive atoms',entries)

if __name__=='__main__':replay()
