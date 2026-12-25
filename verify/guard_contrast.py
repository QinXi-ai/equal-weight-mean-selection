"""A fixed-total rank-one precision bound. All comparisons use rationals."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from collections import Counter

U = F(7, 10)
K = F(14, 15)


def j(u):
    """Here u=1/S. The coefficient multiplying zz' on the slice."""
    t = U-u
    return K*t*t*(F(1, 2)-3*t/4+t*t)


def c(t):
    return K*t*(1-9*t/4+4*t*t)


def deriv(t):
    return K*(1-9*t/2+12*t*t)


@lru_cache(None)
def root(a):
    assert a >= 0
    return F(isqrt((a.numerator << 144)//a.denominator)+1, 1 << 72)


@lru_cache(None)
def scalar(a, b):
    # a <= u <= b.  The function c is increasing, deriv is a convex quadratic.
    f0, f1 = U-b, U-a
    J, C = j(a), c(f1)
    dp = deriv(max(f0, min(f1, F(3, 16))))
    assert dp > 0 and 0 <= j(b) <= J
    f = max(0, C-a*dp/2)
    r0 = b/(1-b/4) + 4*J
    return J, C, f, r0


def upper(a, b, x, y):
    # x <= R/T <= y. Upper bounds only. q=1/(1+jR), H=T/S.
    J, C, f, r0 = scalar(a, b)
    if r0 >= 1:
        return None
    D = 1/(4-r0)
    H0 = 1+2*D*b
    if a == 0:
        H = H0
    else:
        v = J*y*H0
        H = 1+D*b*(1+v/(a+v))
    q = b/(b+j(b)*x)
    m = 1+root(1-x)
    tau = b+m*m*J*q
    A = D/(1-r0/2)
    if tau*A >= 8:
        return None
    w = root(y*H)
    L = (1+A*m*q*q*C*b*w)/(1-A*tau/8)
    return (tau*L*L + 2*m*q*C*b*w*L + C*C*b*H*H*q*y*y
            + (C+b*f)*y*H)


def verify():
    assert __debug__
    assert deriv(F(3, 16)) > 0 and j(0) == F(10633, 50000)
    todo = [(F(0), U, F(0), F(1), 0)]
    levels = Counter()
    area = 0
    worst = 0
    while todo:
        a,b,x,y,t = todo.pop()
        val = upper(a,b,x,y)
        if val is not None and val < F(999, 1000):
            levels[t] += 1
            area += (b-a)*(y-x)
            worst = max(worst, val)
            continue
        assert t < 42, (a,b,x,y,val)
        if (b-a)*3 >= y-x:
            h = (a+b)/2
            todo.extend([(a,h,x,y,t+1),(h,b,x,y,t+1)])
        else:
            z = (x+y)/2
            todo.extend([(a,b,x,z,t+1),(a,b,z,y,t+1)])
    assert area == U
    print('PASS S>=10/7 rational boxes', sum(levels.values()),
          'max depth', max(levels), 'area', area)
    print('certified upper < 999/1000, display', float(worst),
          'limiting precision', j(0))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    verify()
