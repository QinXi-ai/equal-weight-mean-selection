"""Integer forward differences for the large-dimension regular certificates.

Independent of the Fraction/full-matrix verifier positive_tail.py. The
coefficient order is kept identical for cross replay.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import prod, comb
from collections import Counter
from time import perf_counter
import gzip,sys
from certificate import partitions,path,node
import sparse_replay as sr
import positive_tail as pt
from unbounded import triples


@lru_cache(128)
def raw(m,n):
    b=F(m-n,m-1)
    t=F(n,2*(m-n))
    return sr.IntegerTarget(n,b,[(t,t)]),(t,t)


@lru_cache(2048)
def nums(a,g,r,n,fac):
    D=sum(r)
    m=a+g+len(r)
    codec,v=raw(m,n)
    lo={}
    if a:lo[v]=a
    if g:lo[codec.last]=g
    k,l,y=codec.args(lo,r)
    scale=m*(m-1)*(m-n)**2*prod(m-v for v in fac)
    den=8*D*(D-1)*scale
    z=tuple(q*den//y[0]for q in y)
    assert all(q*den==p*y[0]for q,p in zip(y,z))
    return k,l,z


@lru_cache(16)
def scheme(can,deg):
    out=[]
    for i in range(deg+1):
        for j in triples(i):
            if any(t and not yes for t,yes in zip(j,can)):continue
            factors=[(q,comb(j[0],idx[0])*comb(j[1],idx[1]))for q,(idx,x)in enumerate(out)
                     if idx[0]<=j[0]and idx[1]<=j[1]]
            out.append((j,factors))
    return tuple(out)


def systems(n,edge=False):
    N,D,fac=pt.TABLE[n]
    for L in range(1,D+1):
        parts=sorted(pt.blocks(N,L,n),key=lambda p:-p[0][0])
        if edge:
            tags={0,1,n-1,n,N-L,N-L-1,N-L-n,(N-L)//2}
            parts=[(b,c)for b,c in parts if b[0]in tags and any(c)]
        for r in partitions(D,L):
            for base,can in parts:
                vals=[];shape=None
                for j,factors in scheme(can,4+len(fac)):
                    k,l,y=nums(base[0]+j[0],base[1]+j[1],r,n,fac)
                    if shape is None:shape=(k,l)
                    assert (k,l)==shape
                    z=list(y)
                    for q,t in factors:
                        z=[u-t*v for u,v in zip(z,vals[q])]
                    assert z[0]>0
                    vals.append(z)
                    yield L,r,base,can,j,(k,l,z)
            nums.cache_clear()


def compare(n,limit=600):
    N,D,fac=pt.TABLE[n]
    it=systems(n,True)
    ref=pt.systems(N,n,D,fac,True)
    for i in range(limit):
        L,r,base,can,j,(k,l,z)=next(it)
        L1,r1,b1,c1,j1,A,y,N0=next(ref)
        assert (L,r,base,can,j)==(L1,r1,b1,c1,j1)
        assert len(z)==len(y) and all(u==q*z[0]for u,q in zip(z,y))
        assert sr.choices(k+(n,)*len(l),n)[-1]==N0
    print('PASS prefix comparison against Fraction systems',n,limit,flush=True)


def run(n,build=False,edge=False):
    if not __debug__:raise RuntimeError('Run without -O')
    N,D,fac=pt.TABLE[n]
    pt.checks(N,n,D,fac)
    key=f'n{n}_posinf'
    codec=raw(N,n)[0]
    clock=perf_counter()
    def gen(seq):
        from local_build import solve
        prev=None
        for step,(L,r,base,can,j,args)in enumerate(systems(n,edge)):
            if L!=prev:
                print('parts',L,step,'seconds',round(perf_counter()-clock,2),flush=True)
                prev=L
            line=next(seq,None)
            if not line:
                line=solve(codec,args)
                if not line:raise ArithmeticError((n,L,r,base,can,j))
            yield line
    def replay():
        total=hits=0
        with gzip.open(path(key),'rb')as f:
            for L,r,base,can,j,args in systems(n):
                hits+=codec.check(args,f.readline())
                total+=1
            assert not f.read()
        sr.clear()
        print('PASS unbounded',key,'n',n,'m>=',N,'laws',total,'atoms',hits,
              'integer difference replay',flush=True)
        return total
    if edge:
        total=sum(1 for _ in gen(iter(())))
        print('PASS edge trial',n,total,flush=True)
        return total
    if build:
        from resume import write
        return write(key,gen,replay)
    return replay()


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    for item in sys.argv[2:]:
        n=int(item)
        if sys.argv[1]=='compare':compare(n)
        else:run(n,sys.argv[1]=='build',sys.argv[1]=='edge')
