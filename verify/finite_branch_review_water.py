"""Exact coefficient check for the strengthened water bound.

Uses the sparse integer polynomial class in finite_branch_review_audit.py.
Run python -B finite_branch_review_water.py. No law files are needed.
"""
from math import isqrt
from finite_branch_review_audit import Poly


def endpoint_polynomial():
    x = Poly.var(0)
    N = 1+5*x*x+20*x**3
    D = N*(1+3*x+4*x*x+4*x**3)-(10-2*x)*x**4
    L,M,P = D-2*x*N,D-4*x*N,D-2*x**3*N
    K = L-x*x*P
    U = L+K
    v = (1-x*x)**2*N*N
    assert D-7*x*N == N*(1-2*x)**2+x**3*(4-10*x+22*x*x+80*x**3)
    F = 4*L**2*K*(P*L*M-v*D)-P*x*x*U**2*(P*L*D+4*v*(M+D))
    assert min(i for i,_,_,_ in F) == 6 and max(i for i,_,_,_ in F) == 42
    # F(y/(2*(1+y))) times [2*(1+y)]**42.
    Q = sum(c*x**i*(2+2*x)**(42-i) for (i,_,_,_),c in F.items())
    assert set(Q) == {(i,0,0,0) for i in range(6,43)}
    assert all(c>0 for c in Q.values())
    print('PASS powers 6..42, coefficients',len(Q),'min',min(Q.values()),
          'leading',Q[42,0,0,0])


def old(n):
    return 1+(3*n+isqrt(n*(n+4)**2-1)+2)//2


def new_good(n,d):
    # Multiply the new squared-root threshold inequality by 2 and
    # by the positive denominator 20 + (n+5)*sqrt(n).
    a = 2*(d-1)-3*n
    c = 20*a-(n+4)*(n+5)*n+10*n
    v = (n+5)*a-20*(n+4)-2
    if v < 0:
        return c >= 0 and c*c >= n*v*v
    return c >= 0 or n*v*v >= c*c


def check():
    gains = []
    for n in range(4,2001):
        d = old(n)
        delta = 2*(d-1)-3*n
        assert delta**2 >= n*(n+4)**2 > (delta-2)**2 and delta >= 2
        assert new_good(n,d) and not new_good(n,d-2)
        if new_good(n,d-1):
            gains.append((n,d-1))
    assert len(gains) == 398
    print('PASS n=4..2000, improved integer thresholds',len(gains),'first',gains[:8])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    endpoint_polynomial()
    check()
