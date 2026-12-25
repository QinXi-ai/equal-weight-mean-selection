"""Retain the weighted first and second moments in the reciprocal cost."""
from collections import Counter
from sys import argv
from anchor_rational import F
import review_band5_signed as signed
import review_band4_refine as base

stats=Counter()
raw=signed.shift_bound


def lower(d0,d1,U,Up,K,m0,m,c,L,R,J,Jp):
    assert 0<=d0<=d1<=K and 0<U<=Up and 0<=m0<=m and L<=R and 0<=J<=Jp
    # x=d+Z/U lies in (0,K].  Apply Cauchy with weights K-x to
    # sum w_i (K-x_i)*Z_i^2/x_i, using both Z_i and |Z_i|.
    t=min(d1,max(d0,K/2))
    cross=max((K-2*d)*s for d in (d0,d1) for s in (L,R))
    den=m*t*(K-t)+cross/(U if cross>=0 else Up)-J/Up**2
    left=(K-(d1 if L>=0 else d0))*L-Jp/U
    right=(K-(d0 if R>=0 else d1))*R-J/Up
    mass=m0*(K-d1)-R/(U if R>=0 else Up)
    num=max(0,left,-right,c*mass)
    if den<0 or (not den and num):return None
    if not num:return J/K
    return (J+num*num/den)/K


def shift(T,Tp,U,Up,m0,m,c,C,yB,YB,B0,z,neg,A,K,Q,l,h):
    result=raw(T,Tp,U,Up,m0,m,c,C,yB,YB,B0,z,neg,A,K,Q,l,h)
    if result is None:return None
    neg,z=result
    den=T*U*A-Q
    if den<=0 or not B0:return result
    w,W=T/Up,Tp/U
    L=(w if l>=0 else W)*l
    R=(W if h>=0 else w)*h
    J=max(m0*c*c,yB+w*max(F(0),l,-h)**2)
    Jp=YB+W*max(l*l,h*h)
    d0=max(F(0),A-h/(U if h>=0 else Up))
    d1=min(K,A-l/(Up if l>=0 else U))
    cost=lower(d0,d1,U,Up,K,m0,m,c,L,R,J,Jp)
    rhs=Q+max(((T if l>=0 else Tp)*l-Q)**2,((Tp if h>=0 else T)*h-Q)**2)/den
    stats['rows']+=1
    if cost is None or cost>rhs:
        stats['excluded']+=1
        return None
    bound=signed.residual_cost(rhs-cost,Tp-m0*U,d1,C,U,K,B0)
    stats['improved']+=int(bound<z)
    return neg,min(z,bound)


def run(*args):
    assert signed.shift_bound is raw
    try:
        signed.shift_bound=shift
        print('Cauchy reciprocal costs',flush=True)
        return base.run(*args)
    finally:
        signed.shift_bound=raw
        print('Cauchy rows',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
