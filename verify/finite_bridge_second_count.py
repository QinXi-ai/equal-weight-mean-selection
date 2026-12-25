"""Cap the second exceptional type inside a padded special set."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil

from finite_bridge_count_dp import UNIT,floor,target
from finite_bridge_single_guard import upper


def fraction(u,z,y):
    return y*(y-u)*(1-2*z)/(z*(z-u)*(1-2*y))


@lru_cache(maxsize=2048)
def intervals(u,z,J):
    assert 0<u<z<F(1,2)
    out=[]
    for j in range(J):
        a,b=u,z
        p=F(j,J)
        for _ in range(18):
            mid=(a+b)/2
            if fraction(u,z,mid)<=p:a=mid
            else:b=mid
        assert fraction(u,z,a)<=p
        out.append((a,F(j+1,J)))
    return out


@lru_cache(maxsize=512)
def scores(d,u,z):
    out=[]
    for J in (1,2,3,4,5,6,8):
        data=intervals(u,z,J)
        slack=sum(2-p-F(1,p.denominator) for _,p in data if p<1)
        for i in range(32):
            a=u*F(i,32)
            rate=max(p*(1-2*l)/(l-a)**2 for l,p in data)
            row=(rate*(1-2*a)**2,-rate*2*a*(1-a),d*rate*a*a+slack)
            out.append(tuple(ceil(r*UNIT) for r in row))
    return out


def bound(d,u,z,lo,Z):
    assert lo>=0 and Z>=0
    v=ceil(Z*UNIT)
    w=floor(lo)
    raw=min(A*v+B*w+C*UNIT for A,B,C in scores(d,u,z))
    return min(d,max(0,raw//(UNIT*UNIT)))


@lru_cache(maxsize=2048)
def padding(d,M,K,KB):
    assert 1<=KB<K<=M
    N=target(d,M,K)
    assert K<=N
    NB=max(b for b in range(N+1) if upper(N,K,b)<=KB)
    assert KB<=NB<=N
    for k in range(2,K+1):assert upper(N,k,NB)<=KB
    return N,NB


def sufficient(g,a,c,z,u):
    if g.subcap is None or g.subcap>=g.K:return True
    _,NB=padding(g.d,g.M,g.K,g.subcap)
    lo,hi,var,Z=g.dispersion_info(a,c,z,u)
    if u<=g.second:return True
    if bound(g.d,g.second,g.z,lo,Z)<=NB:return True
    residual=Z-z*z/(1-2*z)
    if residual<0:return True
    return 1+bound(g.d-1,g.second,g.z,max(F(0),lo-u),residual)<=NB
