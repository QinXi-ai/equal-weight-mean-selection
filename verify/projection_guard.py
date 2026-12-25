"""Exact cubic positivity in the finite part of the subset-projection lemma.

No probability certificates and no third party dependencies. Only ONE
verified branch lower bound is needed per pair. The search for that bound
uses integer arithmetic, too.
"""
from fractions import Fraction as F
from math import isqrt
from collections import Counter


def branch_floor(d,n,p,den):
    D=d-2*p+1
    assert 2<=p<=n and D>0
    disc=p*D*(4*n*(d-p)*(n-p)+p*D)
    # Upper bound the radical before subtracting it.
    root=isqrt(disc*den**2-1)+1
    return (p*(2*n*(d-p)-D)*den-root)//(2*d*n*(p-1))


def lower(d,n):
    # For the small-d corner b may differ from the scalar branch only
    # in the last few places. Keep the regular branch exact.
    reg=F(d+1-n,d)
    den=10**12
    # Early termination is safe: any lower bound reaching theta<=1/4
    # already proves the analytic branch applicable.
    v=0
    for p in range(2,min(n,d//2)+1):
        v=max(v,branch_floor(d,n,p,den))
        if (4*n-1)*v>=3*n*den:break
    return max(reg,F(v,den))


def bernstein(b,n,d,t):
    """Thrice the coefficients in degree 3, in the order 0 through 3.
    Substitute x=t*y. Positive denominators are removed by the caller.
    """
    q=1-2*t
    u=1-b/n
    a=b*(n-2*t)
    z=b*(n-(d+1)*t)
    c=(d-1)*n*u*u*t**3
    # (a(1-y)+zy) ((1-y)+qy)^2 - c y (1-y)^2
    return (3*a, 2*a*q+z-c, a*q*q+2*z*q, 3*z*q*q)


def positive(coeff,depth=0):
    assert depth<24 and coeff[0]>=0 and coeff[-1]>=0,coeff
    if min(coeff)>=0:return 1,depth
    a,b,c,d=coeff
    m=a+3*b+3*c+d
    left=(8*a,4*(a+b),2*(a+2*b+c),m)
    right=(m,2*(b+2*c+d),4*(c+d),8*d)
    l,i=positive(left,depth+1)
    r,j=positive(right,depth+1)
    return l+r,max(i,j)


def check(d,n):
    b=lower(d,n)
    assert F(n,2*n-1)<b<1 and b>=F(d+1-n,d),(d,n,b)
    t=(1-b)/(1-b/n)
    if 4*t<=1:return 'small theta',0,0
    if 2*d*t<=n:return 'long budget',0,0
    try:
        c=bernstein(b,n,d,t)
        from math import lcm
        z=lcm(*(x.denominator for x in c))
        return ('cubic',)+positive(tuple(x.numerator*(z//x.denominator)for x in c))
    except AssertionError:
        print('failed cubic',d,n,b,t,flush=True)
        raise


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    counts=Counter()
    intervals=0
    maximum=0
    for d in range(4,400):
        for n in range(max(4,(d+1)//4+1),d):
            tag,size,depth=check(d,n)
            counts[tag]+=1
            intervals+=size
            maximum=max(maximum,depth)
    print('PASS mixed-subset cubic',sum(counts.values()),'pairs',dict(counts),
          'subintervals',intervals,'max depth',maximum,flush=True)
    return counts


if __name__=='__main__':tests()
