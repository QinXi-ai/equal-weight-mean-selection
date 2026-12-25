"""Rational sufficient probabilities for a nonnegative rotated column.

Use inputs in fractions.Fraction or another exact rational field. The
tests guarantee a latent perturbation with zero weighted displacement.
"""
from fractions import Fraction as F
from math import isqrt


def exact(x):
    assert hasattr(x,'numerator') and hasattr(x,'denominator')
    return F(x) if type(x) is int else x


def upper_sqrt(x):
    if x in (0,1):
        return x
    scale=10**10
    return F(isqrt(x*scale**2//1)+1,scale)


def passes(a0,z0,w,D,P,prob,root=upper_sqrt,sharp=True):
    """Column upper bounds A^2<=a0, A*S<=z0, w>=sum c_i p_i,
    D>=max c_i p_i, P<=min c_i(1-p_i). prob is the chosen probability.
    The optional root function must round UP, e.g. anchor_rational.sqrt.
    """
    a0,z0,w,D,P,prob=map(exact,(a0,z0,w,D,P,prob))
    assert __debug__ and min(a0,z0,w,D)>=0 and P>0 and 0<=prob<=1
    if not a0 or not z0 or not w:
        return True
    if prob<a0:
        return False
    z0=min(z0,a0*w)
    if z0*w<=prob*P*P:
        return True
    if 2*D>P:
        return False
    y=D/P
    R=min(1,root(a0/prob))
    M=z0/(prob*P)
    if M+y>1:
        return False
    for t in (1,max(1,M/R)):
        s=min(M,R*t)
        q=max(2*y,s+y*(1-(s/t)**2) if sharp else s+y)
        u=t*t-y*s
        if q*q*(1+u)>u:
            return False
    return True


def probability(a0,z0,w,D,P,root=upper_sqrt,sharp=True,steps=12):
    """Return a proved adequate mixing probability or None.

    A failed test merely discards that value. Only positive decisions
    certify the construction. In particular this does not need an exact
    algebraic root or continuity of the rounded comparison in prob.
    """
    a0,z0,w,D,P=map(exact,(a0,z0,w,D,P))
    if not a0 or not z0 or not w:
        return 0
    if a0>1:
        return None
    def ok(x):
        return passes(a0,z0,w,D,P,x,root,sharp)
    if ok(a0):
        return a0
    low,high=a0,a0/a0
    if not ok(high):
        return None
    for _ in range(steps):
        mid=(low+high)/2
        if ok(mid):
            high=mid
        else:
            low=mid
    return high
