"""Exact algebra checks for the equality argument. No floating-point decisions.

These tests are independent of the large table. They do not verify the
external adjacent-rounding theorem or replace the arguments by separation.
Run in this directory with python -B -S equality_checks.py.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations
from review_kkt_check import Poly, check_law
from finite_branch_review import winners, root, adjacent_family, onset


def algebra():
    b, e, x, t, m, q, h, p, f, w, z, u, v = map(Poly, 'bextmqhpfwzuv')
    ell, g = 1+e, 1+e-b
    # Completion of the square in one coordinate after multiplying by ell.
    assert ell*((m-x)**2+e*x*x) == e*m*m+(m-ell*x)**2
    # Cross moments, the diagonal remainder and the binary equation.
    assert ell*(x*q+t*m-ell*x*t) == m*q-(ell*x-m)*(ell*t-q)
    diag = b*x+2*x*m-ell*x*x
    assert ell*diag == ell*b*x+m*m-(ell*x-m)**2
    assert diag-m == (2*b-ell)*x*x-(1-2*x)*(m-b*x)
    assert ell*(diag-m) == (ell*x-m)*(b-(ell*x-m))-m*(g-m)
    # On the anchor set n = h+p and b = n*delta.
    B = (h+p)*e
    G = ell-B
    r = p-f
    m0 = h+f
    x0 = h+u
    z0 = ell*x0-m0
    assert e*r*(h+p-r)-ell*f*(1-f) == f*(f-G)+e*h*(p-2*f)
    var = B*x0+2*x0*m0-ell*x0*x0-m0*m0
    assert ell*var == e*r*(h+p-r)-z0*(z0-B)
    assert z0 == e*h+ell*u-f
    # Midpoint argument. For n>=4 the anchor variance term with b=s
    # exceeds 1/2 by (2n-7)/(4(2n-1)). A positive tail bias gives
    # t > (1-b)/(1-e), and the exchange upper bound is strictly lower.
    assert 3*(2*p-3)-2*(2*p-1) == 2*p-7
    assert f*(1-f)+(u-f)**2 == u*(1-u)+(1-2*u)*(f-u)
    assert t*(b-ell*t)-t*(1-2*t) == t*((1-e)*t-(1-b))
    assert 2*(1-b*b)-(4-5*b) == (2*b-1)*(2-b)
    # The two subset slacks after using the sphere equation. Here u=rho,
    # v=sum of coordinates and q=|A|. Subtract the best cost of a layer.
    def extra(q):
        return u*(q-p)*(q-p+1)+(1+u)*v+2*u*q*v-(1+(2*p-1)*u)*v
    assert not extra(p-1)
    assert extra(p-2) == -2*u*(v-1)
    # Compare to the left neighbor and verify the strict shape condition.
    D = q
    assert (p-1)**2*(D+2)*z**2-p*(p-2)*D*(z+1)**2 == (
        (D+2*(p-1)**2)*z*z-p*(p-2)*D*(2*z+1))
    assert (D+2*p-2)*z-(p-2)*(z+2*p*D-(2*p-1)*z) == (
        (D+2*(p-1)**2)*z-2*p*(p-2)*D)
    # Both winners of the internal family have the same edge shape.
    j = 2*t*t-1
    d = 2*j+4*t**3-3*t
    X = 2*t*j
    for k in (j,j+1):
        assert (X-k)*(2*t+1) == 2*d*k-(2*k-1)*(X+k)
    print('PASS 18 exact polynomial identities for equality, exchanges and ties')


def profile(d,n,p,b,enumerate_all=False):
    """Check the complete second moments by orbit, then small raw count sets."""
    X = d*b
    ell = 1+b/n
    D = d-2*p+1
    t = p/(X+p)
    rho = (X-p)/(2*d*p-(2*p-1)*(X+p))
    x0 = n-d*t
    a = d*t
    assert 0<t<F(1,2) and x0>0 and 2*a>2*p-1
    assert 2*t*(1+d*rho)==1+(2*p-1)*rho
    assert (2*b-ell)*p*d*D==(p-1)*(X-p)**2
    mu = (b*t-ell*t*t)/(1-2*t)
    lo = p-d*mu
    assert lo == p*(p*D-(p-1)*(X-p))/((X+p)*D)
    assert 0<lo<1 and 0<mu<1
    m0 = n-d*mu
    assert m0 == n-p+lo
    w,z = ell*x0-m0,ell*t-mu
    assert z == b*(1+rho)/(2*(1+d*rho)) and w+d*z==b
    # Orbits of moments on the anchor, a tail and a pair of distinct tails.
    def avg(fn):
        return lo*fn(p-1)+(1-lo)*fn(p)
    pair = avg(lambda q:F(q*(q-1),d*(d-1)))
    mixed = avg(lambda q:F(q*(n-q),d))
    assert avg(lambda q:(n-q-x0)**2)==b*x0*(1-x0/n)
    assert mu-2*t*mu+t*t == b*t*(1-t/n)
    assert pair-2*t*mu+t*t == -b*t*t/n
    assert mixed-t*m0-x0*mu+x0*t == -b*x0*t/n
    assert ell*pair == mu**2-z**2
    assert ell*mixed == m0*mu-w*z
    assert w*(w-b)==b/n*m0*(n-m0)-ell*lo*(1-lo)
    assert z*(b-z)==mu*(ell-b-mu)
    assert (p==n)==(rho==1)==(m0<1)
    assert a>2-F(1,n)
    assert x0-(n-p)<F(1,2)
    assert b*(1-F(1,n))>F(1,4)
    if n>=4:
        assert F(3,2)*b*(1-F(3,2*n))>F(1,2)
    if p<n:
        assert m0-b*x0>=(n-p)*(mu+b*t)
        assert max(1-b,2-5*b/2)<1-b*b
    if p>=3:
        assert (d-1)*rho>(p-2)*(1+rho)
    if enumerate_all:
        from math import comb
        atoms = {}
        for q,pr in ((p-1,lo),(p,1-lo)):
            for subset in combinations(range(1,d+1),q):
                atoms[(n-q,)+tuple(int(i in subset) for i in range(1,d+1))] = pr/comb(d,q)
        total,used,_ = check_law(d,n,t,rho,b,atoms)
        assert total==used
    return (t/n).denominator


def tests():
    examples = {(6,3):(9,7), (9,4):(12,10), (40,14):(70,63)}
    checks = raw = 0
    cases = {(d,n) for d in range(4,161) for n in range(2,37)}
    cases.update(adjacent_family(k)[:2] for k in range(2,101))
    cases.update((onset(s*s)[0],s*s) for s in range(2,51))
    for d,n in sorted(cases):
        dens = []
        for p in winners(d,n):
            m,q,c = root(d,n,p)
            if isqrt(q)**2!=q:
                assert len(winners(d,n))==1
                continue
            b=F(m-isqrt(q),c*d)
            brute=(d,n) in {(4,2),(6,3),(9,4)}
            dens.append(profile(d,n,p,b,brute))
            checks+=1
            raw+=int(brute)
        if (d,n) in examples:
            assert tuple(dens)==examples[d,n],(d,n,dens)
    print('PASS',checks,'rational winner profiles, including',raw,'complete count enumerations')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    algebra()
    tests()
