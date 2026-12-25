"""Integer checks for the improved analytic water threshold.

Only Python's standard library. An integer polynomial of degree at most d
which vanishes at d+1 distinct integers vanishes identically. The first
part uses that observation on the cleared polynomial, not sampling n.
"""
from fractions import Fraction as F
from math import isqrt


G = (80, 64, 503, -3, -4, -1932, -2968, -3400, -800,
     1152, 560, -368, -320, -64)


def identity():
    # The two terms on the left have degree at most 20 and 24.
    # The right side has degree 4+5+2+13=24.
    for x in range(2, 27):
        D = 1+3*x+4*x*x+4*x**3
        L, M, P = D-2*x, D-4*x, D-2*x**3
        K = L-x*x*P
        U, t = L+K, (1-x*x)**2
        assert K == (1-x*x)*(1+x+4*x*x+2*x**3)
        assert D-7*x == (1-2*x)**2+4*x**3
        assert P-L == 2*x*(1-x*x)
        # Rebuild the discriminant from the unscaled water variables.
        n, m = F(1, x*x), F(D, 2*x**3)
        b = (m-n)/(m-1)
        u = 1-b/n
        theta = (1-b)/u
        A = 1-2*theta
        J = (1-1/(2*b*n-1)**2)/4
        B = n*(1-b)**2/(4*b*A)
        C = (1-b)**2/(4*b*b*A*A*J)
        assert (b, theta, A, J) == (F(L, P), F(2*x, D), F(M, D), F(L*K, U*U))
        assert B == F(t*D, P*L*M)
        assert C/B == F(x*x*P*D*U**2, L**2*M*K)
        delta = 4*(1-B)-C/B*(1+4*B*A*(1+A))
        assert delta == ((1-B)*(4*B-C)-B*C*(2*A+1)**2)/B
        lhs = 4*L**2*K*(P*L*M-t*D)-P*x*x*U**2*(P*L*D+4*t*(M+D))
        rhs = x**4*(1+x)**5*(1+4*x*x)*sum(c*x**i for i, c in enumerate(G))
        assert delta*P*L**3*M*K == lhs == rhs
    cost = sum(F(-c, 2**(i-2)) for i, c in enumerate(G) if c < 0)
    assert cost == F(8789, 16)
    assert 80+(503-cost)/4 == F(4379, 64) > 0
    print("PASS cleared water discriminant degree <= 24, 25 integer evaluations")
    print("PASS G(x) >=", 80+(503-cost)/4, "on [0, 1/2]")


def seams():
    # In each row cover every r>=R, every 4<=n<=r^2/z.
    # Multiplying the endpoint inequality by 2 z^(3/2) gives
    # sqrt(z) * (2*z*(R^3-1)-3*R^2) >= R^3+4*R*z.
    rows = [(8, ".797"), (9, ".772"), (10, ".751"), (12, ".728"), (15, ".706"),
            (18, ".692"), (20, ".685"), (25, ".673"), (30, "2/3"), (30, ".666"),
            (60, "3/4")]
    for R, s in rows:
        z = F(s)
        a = 2*z*(R**3-1)-3*R**2
        b = R**3+4*R*z
        assert a > 0 and z*a*a > b*b
    print("PASS eleven small-budget seams at ten scales", rows)


def comparison():
    def first(n, old):
        # Exact ceiling in d, then directly check the squared inequality.
        # New: 2(d-1)-3n >= (n+4)*sqrt(n).
        # Old: (10(d-1)-15n)*sqrt(n) >= 5n^2+24n+200.
        if old:
            w = 5*n*n+24*n+200
            x = isqrt((w*w-1)//n)+1
            d = 1+(15*n+x+9)//10
            good = lambda i: 10*(i-1) >= 15*n and n*(10*(i-1)-15*n)**2 >= w*w
        else:
            x = isqrt(n*(n+4)**2-1)+1
            d = 1+(3*n+x+1)//2
            good = lambda i: 2*(i-1) >= 3*n and (2*(i-1)-3*n)**2 >= n*(n+4)**2
        assert good(d) and not good(d-1)
        return d

    out = [(n, first(n, True), first(n, False)) for n in (10, 12, 36, 100, 10000)]
    assert all(old > improved for _, old, improved in out)
    print("PASS examples (n, old d, new d)", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    identity()
    seams()
    comparison()
