"""Fourth moments and a prefix-mass test for centered peeling.

For exposure mass s and sign eps(s), put h(s)=integral eps(x)/(T-x)dx.
The test function is eps-h on exposed mass and -h on the remainder.
It has mean zero and squared norm pT when exposure stops at pT.
"""
from fractions import Fraction as F
from functools import lru_cache

from review_local_mass import ceil, floor, up


# At a pT prefix, integral (f^2-p)^2 <= cv*pT.
PAIRS=tuple((F(p),F(v)) for p,v in (
    ('.05','.951'),('.10','.904'),('.20','.819'),('.30','.750'),
    ('.40','.709'),('.50','.72'),('.60','.82'),('.70','1.07'),
    ('.80','1.64'),('.90','2.89')))


def log_bounds(p):
    # log(1/(1-p)) = 2 atanh(p/(2-p)).
    x=p/(2-p)
    n=96
    v=2*sum(x**i/i for i in range(1,2*n,2))
    rest=2*x**(2*n+1)/((2*n+1)*(1-x*x))
    return floor(v),ceil(v+rest)


def rexp(r):
    # Lower bound for r exp(-r), by odd-degree Taylor with remainder.
    assert 0<=r<3
    v=F(1)
    for i in range(21,0,-1):
        v=1-r*v/i
    return r*v


@lru_cache(None)
def fourth_moment(p,cv):
    # The envelope G(h) below has second derivative
    # 4(2-r)exp(-r)-12(1-p) >= -16, with r=(L+h)/2.
    assert __debug__ and 0<p<1
    lo,hi=log_bounds(p)
    assert 0<lo<=hi<3
    n=128
    step=hi/n
    def endpoint(h):
        # r exp(-r) has no interior minimum on a nonnegative interval.
        z=min(rexp((lo+h)/2),rexp((hi+h)/2))
        return 9*p-16*z+(8*h-6*h*h)*(1-p)
    G=max(endpoint(i*step) for i in range(n+1))+2*step**2
    assert G<p*(cv+p),(p,ceil(G/p-p),cv)
    return ceil(G/p-p)


def prefix(frac,cut,T,U,A_U,y,Qrel,B1,f):
    """Upper M/T using lower T and upper U, aU, E_c/(UB), Q/B, B.

    Q=H(H_eq-H).  A larger tolerance in the actual peeling also works.
    """
    assert __debug__ and min(cut,T,U,B1,f)>0 and min(A_U,y,Qrel)>=0
    g=1-y/4
    assert 0<g<=1
    for p,cv in PAIRS:
        if p>=frac:
            break
        M=p*T
        factor=1-g*cut**2*M/(8*U)
        if factor<=0:
            return p
        lhs=cut**2*M*(g/factor)**2
        rhs=Qrel*min(F(1),B1/f**2)*(A_U+up(y*B1*U*cv/M))
        if lhs>rhs:
            fourth_moment(p,cv)
            return p
    return frac


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for p,v in PAIRS:
        print('PASS fourth moment at',p,'variance upper',fourth_moment(p,v),
              'target',v,flush=True)
