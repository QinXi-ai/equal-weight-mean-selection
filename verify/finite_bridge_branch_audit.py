"""Recheck both affine branches on x itself and recover their moment coefficients."""
from collections import Counter
from fractions import Fraction as F
import sys

from outward import I, UNIT
from finite_bridge_branch import read, profiles
from finite_bridge_regression_audit import geometry, rank, Joint, inspect


def zero(x):
    assert x.lo <= 0 <= x.hi and (x.hi-x.lo)*(1<<120) < UNIT


def recover(obj):
    _,g,_,y,dy,w,dw=obj
    zero(g-F(1,2))
    def coeff(a,da):
        v=g*da-a
        return (4*(g*a-v),16*v)
    return coeff(y,dy),coeff(w,dw)


def moments(rec,levels):
    d,n,z,t,rho,f,R,S,*turn=rec
    assert 2<=n<d and 0<z<F(1,2)
    assert abs(t)<1 and abs(rho)<1 and f>0
    b=F(d+1-n,d)
    alpha=1+b/n
    assert 2*b>alpha
    assert 1-F(d*(n-1),n*(d-1))*alpha==F(d+1-2*n,n*n*(d-1))>0
    mu=(b,-alpha)
    iden=(1,-2)
    A=F(n,d)
    B=F(n*(n-1),d*(d-1))
    probs=(1/(1+f*f),f*f/(1+f*f))
    terms=[(p,*recover(obj)) for p,obj in zip(probs,levels,strict=True)]
    for i in range(2):
        zero(A*sum(p*Y[i] for p,Y,W in terms)-mu[i])
        for j in range(2):
            target=iden[i]*mu[j]+iden[j]*mu[i]-alpha*iden[i]*iden[j]
            zero(B*sum(p*(Y[i]*Y[j]-W[i]*W[j]) for p,Y,W in terms)-target)


def check_boxes(d,n,X,boxes,stats,base=Joint):
    if not boxes:return
    guard=base(d,n,X)
    def additional(a,c,z,u,rhs,den):
        lo,hi,var,Z=guard.dispersion_info(a,c,z,u)
        stats['atoms']+=inspect(d,n,guard.lam,a,c,z,u,hi,var,Z,
                                max(F(0),rhs/den),boxes[a,c,z,u])
        stats['rectangles']+=1
        return 'inspected'
    guard.additional=additional
    for key in boxes:assert guard.spread(*key)=='inspected'


def audit(idx):
    stats=Counter()
    for rec,joint,boxes in read(idx):
        d,n,z,t,rho,f,R,S,*turn=rec
        levels=profiles(d,n,t,rho,f,*turn)
        moments(rec,levels)
        for obj,bound in zip(levels,(R,S),strict=True):
            assert 0<bound<F(1,n)
            rank(geometry(obj,z),bound,max(F(1,2),(n-1)*bound))
            stats['curves']+=1
        assert joint or not boxes
        check_boxes(d,n,I(d+1-n),boxes,stats)
        stats['cells']+=1
    print('PASS ordinary Bernstein and recovered moments',idx,dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    for idx in sys.argv[1:]:audit(idx)
