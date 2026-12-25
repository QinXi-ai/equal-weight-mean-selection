"""Integral rate budget for an upper endpoint of the exceptional count."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import ceil
from finite_bridge_single_guard import fraction,upper


UNIT=1<<40


@lru_cache(maxsize=8192)
def lower(t,u,p):
    if p==0:return t
    if p>=fraction(t,u,u):return u
    l,r=t,u
    for _ in range(20):
        w=(l+r)/2
        if fraction(t,u,w)<=p:l=w
        else:r=w
    return l


def partitions(t,u):
    # For y>u the label is marked with probability one.
    for den,groups in [(1,1),(24,2),(8,3),(6,4),(5,5)]:
        for cuts in combinations(range(1,den),groups-1):
            ps=[F(q,den) for q in cuts]
            if ps and ps[-1]>=fraction(t,u,u):continue
            yield [(lower(t,u,l),p) for l,p in zip([F(0)]+ps,ps+[F(1)])]


@lru_cache(maxsize=4096)
def costs(p,n):
    # Least group size whose count cap is at least j.
    return tuple(0 if j==0 else 1 if j==1 else 2+(j-2)*p.denominator//p.numerator
                 for j in range(n+1))


def minimize(rows,need):
    data=None
    for index,(price,p) in enumerate(rows):
        vals=[price*i for i in costs(p,need)]
        if data is None:data=vals
        elif index==len(rows)-1:
            return min(x+y for x,y in zip(data,vals[::-1]))
        else:
            data=[min(data[j]+vals[i-j] for j in range(i+1)) for i in range(need+1)]
    return data[need]


@lru_cache(maxsize=256)
def budget(t,u,need):
    assert 0<t<u<F(1,2) and need>=1
    layouts=list(partitions(t,u))
    cuts={l for layout in layouts for l,p in layout}
    out=[]
    for i in range(1,32):
        a=t*F(i,32)
        prices={l:floor((l-a)**2/(1-2*l)) for l in cuts}
        best=max(minimize([(prices[l],p) for l,p in layout],need) for layout in layouts)
        out.append((ceil((1-2*a)**2*UNIT),ceil(-2*a*(1-a)*UNIT),ceil(a*a*UNIT),best))
    return out


def floor(x):
    return (x*UNIT)//1


@lru_cache(maxsize=1024)
def target(d,M,K):
    n=max(v for v in range(d+1) if upper(d,M,v)<=K)
    assert n<d and all(upper(d,M,v)<=K for v in range(n+1))
    return n


def excludes(d,t,u,T,Z,need):
    assert T>=0 and Z>=0
    top=ceil(Z*UNIT)
    bottom=floor(T)
    return any(A*top+B*bottom+(C*d-bound)*UNIT<0 for A,B,C,bound in budget(t,u,need))


def sufficient(d,M,K,t,u,l,r,Z,z):
    cap=target(d,M,K)
    if excludes(d,t,u,l,Z,cap+1):return True
    residual=Z-z*z/(1-2*z)
    if residual<0:return True
    return cap>0 and excludes(d-1,t,u,max(F(0),l-r),residual,cap)
