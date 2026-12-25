"""Check the numerical examples and the tangency calculation in both readings.

Use only integers, rational arithmetic and rational bounds on sqrt(89).
The grid here describes the graph at budget fourteen, not the full table.
"""
from fractions import Fraction as F
from math import isqrt

from finite_branch_review import winners, onset
from review_kkt_check import Poly


def tangency():
    d, n, p, B, t = map(Poly, 'dnpbt')
    D, H = d-2*p+1, d*B+p
    L, R = 2*d*t-2*p+1, 1-2*t
    # R/L equals rho when q=p-1 and q=p have the same cost.
    LN = L*d*t*t+R*((d*t)**2-p*(p-1))
    nLV = L*d*t*(n-t)+R*d*t*(n-d*t)
    A = d*((n+B)*D-2*n*B*(d-1))
    assert n*LN-B*nLV == A*t*t+2*n*(p-1)*H*t-n*p*(p-1)
    # P vanishes at the branch root. The remaining cost is a square.
    P = n*(p-1)*(d*B-p)**2-d*p*D*((2*n-1)*B-n)
    assert p*A+n*(p-1)*H**2 == P
    assert p*(n*LN-B*nLV) == P*t*t-n*(p-1)*(H*t-p)**2
    print('PASS tangency expansion, coefficient and double root')


def table(d,n,t,rho):
    """Minimum count cost at each q for n<=d, by using q distinct tails."""
    assert n<=d and 0<d*t<n and rho>0
    V = d*t*(1-t/n)+rho*d*t*(1-d*t/n)
    cost = [d*t*t+(1-2*t)*q+rho*(q-d*t)**2 for q in range(n+1)]
    return V,cost


def rational_examples():
    cases = [
        # d,n,p,tail denominator,rho,total loss
        (9,4,3,12,F(1,3),F(7,6)), (9,4,4,10,F(1),F(7,6)),
        (26,9,6,36,F(1,4),F(14,13)), (26,9,9,27,F(1),F(14,13)),
        (40,14,7,70,F(1,5),F(21,20)), (40,14,8,63,F(1,5),F(21,20)),
    ]
    for d,n,p,N,rho,loss in cases:
        b = n*(loss-1)
        t = F(n,N)
        assert p in winners(d,n)
        assert t*(d*b+p)==p and rho*(2*d*p-(2*p-1)*(d*b+p))==d*b-p
        V,cost=table(d,n,t,rho)
        assert min(cost)==b*V
        assert [i for i,c in enumerate(cost) if c==min(cost)]==[p-1,p]
        assert [c-b*V for c in cost]==[rho*(q-p)*(q-p+1) for q in range(n+1)]
        if (d,n,p)==(9,4,3):
            assert V==3 and cost==[4,F(8,3),2,2,F(8,3)]
        if (d,n,p)==(9,4,4):
            assert V==F(18,5) and cost==[F(x,5) for x in (72,42,22,12,12)]
    print('PASS all six rational populations, both cost rows and all optimal layers')


def eight_dimensions():
    places=10**30
    lo=isqrt(89*places**2)
    bounds=(F(lo,places),F(lo+1,places))
    assert bounds[0]**2<89<bounds[1]**2
    assert list(winners(8,4))==[3]
    # Check the mass, shape and root identities symbolically modulo s^2-89.
    s=Poly('s')
    def vanishes(expr):
        def power(k):
            return sum(c*89**(len(term)//2) for term,c in expr.items() if len(term)%2==k)
        assert power(0)==power(1)==0
    m=53+s  # pi_i=m/680
    a=32-s  # pi_0=a/85
    r=3*s-8  # rho=r/67
    X=111-3*s  # X/16 = d*b
    vanishes(8*m+8*a-680)
    vanishes(m*(X+3*16)-3*170*16)
    vanishes(r*(48*16-5*(X+3*16))-67*(X-3*16))
    vanishes(8*X**2-3*(2*4*5-3)*16*X+4*3*5*6*16**2)
    # Both the reported rounded value and the best q are valid throughout
    # the rational interval. Each comparison is affine after clearing a
    # positive denominator. The same applies to floor(N*pi_i).
    for N,k,anchor,rounded in [
        (100,9,28,115980435), (1000,91,272,116071950),
        (10_000,918,2656,116150480), (100_000,9181,26552,116151491),
    ]:
        assert 8*k+anchor==N
        for s0 in bounds:
            assert k<=N*(53+s0)/680<k+1
            V,cost=table(8,4,F(4*k,N),(3*s0-8)/67)
            assert V>0 and all(cost[2]<c for i,c in enumerate(cost) if i!=2)
            ratio=1+cost[2]/(4*V)
            assert abs(ratio*10**8-rounded)<F(1,2)
            assert ratio<(623-3*bounds[1])/512
    print('PASS (8,4) exact identities and all four rounded multiset examples')


def staircase():
    intervals=[(1,3,1),(4,10,2),(11,16,3),(17,22,4),(23,28,5),(29,34,6),
               (35,40,7),(40,44,8),(45,46,9),(47,50,14)]
    assert onset(14)[0]==47
    for d in range(1,51):
        assert list(winners(d,14))==[p for lo,hi,p in intervals if lo<=d<=hi]
    print('PASS every plotted dimension for n=14, including both winners at d=40')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    tangency()
    rational_examples()
    eight_dimensions()
    staircase()
