"""Verification utilities for threshold/Bernstein certificates. Standard library only."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import combinations_with_replacement as multisets,chain
import gzip,json
from universal import partitions, target, hull, node
from unbounded import cover,coeff

HERE=Path(__file__).resolve().parent
def path(key):
    return HERE/'laws'/(key+'.jsonl.gz')
def exact_pair(A,y,N,infile):
    line=infile.readline()
    assert line and A and len(A)==len(y)
    assert 0<N<=len(A[0]) and all(len(row)==len(A[0])for row in A)
    den,pairs=json.loads(line)
    assert type(den)==int and den>0
    assert all(type(i)==type(w)==int and 0<=i<len(A[0]) and w>0 for i,w in pairs)
    for row,value in zip(A,y):
        assert sum(row[i]*w for i,w in pairs)==den*value
    return sum(i<N for i,w in pairs)
def infinite(N,n,D,factors):
    for L in range(1,D+1):
        for r in partitions(D,L):
            for base,can in cover(N,L,n):
                for j,A,Y,M in coeff(base,can,r,n,4+len(factors),factors):
                    yield L,r,base,can,j,A,Y,M
def read_inf(key,N,n,D,factors):
    assert __debug__ and N>max([2*n]+list(factors))
    totals=Counter()
    hits=0
    with gzip.open(path(key),'rt',encoding='ascii') as f:
        for L,r,base,can,j,A,Y,M in infinite(N,n,D,factors):
            hits+=exact_pair(A,Y,M,f)
            totals[L]+=1
        assert not f.read()
    print('PASS unbounded',key,'n',n,'m>=',N,'laws',sum(totals.values()),'atoms',hits,dict(totals),flush=True)
    return sum(totals.values())
def omit_zero(n,d):
    return n>=9 or (n in (7,8) and 14<=d<{7:19,8:23}[n])
def one_active(d,grid,inner=None,positive=False):
    nodes=hull(grid)
    if positive:
        assert nodes[1][0]==nodes[1][1]>0
        nodes=nodes[1:]
    if inner is None:
        yield from multisets(nodes,d)
    else:
        lo,hi=inner
        assert grid[0]<lo<hi<grid[-1]
        ends=set(hull([x for x in grid if x<lo]+[lo])+hull([hi]+[x for x in grid if x>hi]))
        if positive:
            ends.remove(node(F(0)))
            assert any(t==y and 0<t<=lo for t,y in ends)
        # Repeated special nodes only require one verification.
        for profile in multisets(nodes,d):
            if any(t in ends for t in profile):yield profile
        for v in sorted(ends-set(nodes)):
            for rest in multisets(nodes,d-1):
                yield tuple(sorted((v,)+rest))
def many_active(d,grid,positive=False):
    nodes=hull(grid)
    if positive:nodes=nodes[1:]
    for H in range(2,d+2):
        for small in multisets(nodes[:-1],d+1-H):
            yield H,small
def required(H,degree):
    for L in range(2,min(H,degree)+1):
        yield from partitions(degree,L)
def data(d,n,b,grid,inner=None):
    assert isinstance(b,F) and F(n,2*n-1)<b<1 and b>=F(d+1-n,d)
    assert all(isinstance(x,F) for x in grid)
    assert grid[0]==0 and grid[-1]==(1-b)/(1-b/n)
    assert all(a<c for a,c in zip(grid,grid[1:]))
    if inner:assert all(isinstance(x,F) for x in inner)
def read_cell(key,d,n,b,grid,inner=None):
    data(d,n,b,grid,inner)
    counts=Counter()
    hits=0;steps=Counter()
    with gzip.open(path(key),'rt',encoding='ascii') as f:
        for prof in one_active(d,grid,inner,omit_zero(n,d)):
            hits+=exact_pair(*target(prof,(2,),b,n),f)
            counts[1]+=1
        for H,small in many_active(d,grid,omit_zero(n,d)):
            D=json.loads(f.readline())
            assert type(D)==int and 2<=D<=512
            steps[D]+=1
            for r in required(H,D):
                prof=small+(node(grid[-1]),)*(H-len(r))
                hits+=exact_pair(*target(prof,r,b,n),f)
                counts[len(r)]+=1
        assert not f.read()
    print('PASS',key,'laws',sum(counts.values()),'atoms',hits,'degrees',dict(steps),flush=True)
    return sum(counts.values())
