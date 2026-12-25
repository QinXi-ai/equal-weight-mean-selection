"""Using forward differences of cleared moment vectors for an unbounded number of labels."""
from universal import *
from math import comb,prod
from itertools import product

def triples(total):
    for i in range(total+1):
        for j in range(total-i+1):
            yield i,j,total-i-j
def cover(N,L,n):
    """Disjoint categories for all k,g,o >= 0 with k+g+o+L >= N."""
    K=max(N-L,n)
    for a in range(K+1):
        G=max(N-L-a,n)
        for b in range(G+1):
            can=(a==K,b==G,True)
            yield (a,b,max(0,N-L-a-b)),can

@lru_cache(80000)
def cleared(args,r,n):
    k,g,o=args
    m=sum(args)+len(r)
    b=F(m-n,m-1)
    u=F(n,m)
    t=F(n,2*(m-n))
    prof=((t,t),)*k+(node(u),)*g+((F(0),F(0)),)*o
    A,Y,N=target(prof,r,b,n)
    den=m*(m-1)*(m-n)**2
    return A,tuple(y*den for y in Y),N
def coeff(base,can,r,n,degree=4,factors=()):
    assert degree==4+len(factors)
    vals={}
    for i in range(degree+1):
        for j in triples(i):
            if any(c and not yes for c,yes in zip(j,can)):continue
            pt=tuple(t+q for t,q in zip(base,j))
            A,Y,N=cleared(pt,r,n)
            multiplier=prod(sum(pt)+len(r)-offset for offset in factors)
            V=[v*multiplier for v in Y]
            for idx,val in vals.items():
                if any(a>b for a,b in zip(idx,j)):continue
                factor=comb(j[0],idx[0])*comb(j[1],idx[1])*comb(j[2],idx[2])
                for h,y in enumerate(val):
                    if y: V[h]-=factor*y
            assert V[0]>0 or (i>4 and not any(V))
            vals[j]=V
            yield j,A,[y/V[0] for y in V] if V[0] else V,N
