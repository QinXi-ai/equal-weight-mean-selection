"""Independent algebra for centering the corrected linear edge weights.

No import from the interval or replay programs. The polynomial equalities
are exact. The explicit profiles below are additional finite regressions.
"""
from fractions import Fraction as F
from itertools import product
from sympy import cancel, symbols


def identities():
    o, h, d, z, w, t, x, j, A, b = symbols(
        "o h d z w t x j A b")
    R = (1+o)*A/(1-2*o*A)
    a1 = (1-3*o)*A-3*o*b
    z1 = o*(a1+b)/(2*(1-2*o))
    delta = (1-2*o)*(1-2*o*A)*(
        R*(1-2*o)*(1-2*z1) - a1-2*o*b-2*(1-o)*z1)
    # Centered coordinate, weighted means, square norm and two slacks.
    # j is a signed coefficient, a=abs(j). d represents the mean of Z.
    Y = (1-2*w)*z+d
    W = j*z+h*(Y-z)
    tests = (
        (W-(j-h)*d, j*(z-d)+2*h*(d-w*z)),
        ((1-2*w)*(W-(j-h)*d), (j-2*w*h)*Y-2*(j-h)*(1-w)*d),
        ((Y-z)**2, 4*w*w*z*z-4*w*z*d+d*d),
        (delta, o*(A*A*(1-o)*(1-3*o)+A*(1-b)*(1-o)**2
                   +2*A*b*o*(1-2*o)+b*o*(2-3*o))),
        ((a1+3*o*b)*(1-2*z1)-(a1+2*o*b)*(1-2*o*A),
         o*(b*(1-2*o*A)+(1-3*o)*A*(A-b))
         +(1-3*o)*A*o**2*(A+b)/(1-2*o)),
        (a1+b, (1-3*o)*(A+b)),
    )
    for lhs, rhs in tests:
        assert cancel(lhs-rhs) == 0
    # Polynomial covariance identity for an arbitrary pair of masses.
    eta, u = symbols("eta u")
    g = lambda y: (eta-u*y)/(1-2*y)
    assert cancel((g(x)-g(t))*(1-2*x)*(1-2*t)-(u-2*eta)*(t-x)) == 0
    assert cancel((x-t)*(g(t)-g(x))*(1-2*x)*(1-2*t)
                  -(u-2*eta)*(x-t)**2) == 0
    print("PASS eight polynomial/rational identities for arbitrary parameters")


def finite():
    witnessed = centered = cases = 0
    for n, j, k in product((8, 9, 11, 13), (1, 2, 3), (1, 2, 3, 4)):
        raw = [1+(i*i+j*i+k) % (k+2) for i in range(n)]
        x = [F(i, sum(raw)) for i in raw]
        o = max(x)
        if o >= F(1, 3) or len(set(x)) == 1:
            continue
        mean = lambda c: sum(i*v for i, v in zip(x, c, strict=True))
        norm2 = lambda c: mean([v*v for v in c])
        # A strictly increasing centered test vector of the water form.
        g = [(F(1, 10)-F(99, 100)*w)/(1-2*w) for w in x]
        Y = [(mean(g)-v)/64 for v in g]
        assert mean(Y) == 0
        d = mean([y/(1-2*w) for w, y in zip(x, Y)]) / (
            1+mean([1/(1-2*w) for w in x]))
        Z = [(y-d)/(1-2*w) for y, w in zip(Y, x)]
        assert mean(Z) == d == mean([w*z for w, z in zip(x, Z)])
        ymax = max(map(abs, Y))
        assert abs(d) <= o*ymax/(2*(1-2*o))
        cy = mean([w*y for w, y in zip(x, Y)])
        assert cy > 0
        diff = [y-z for y, z in zip(Y, Z)]
        assert norm2(diff) == 4*norm2([w*z for w, z in zip(x, Z)])-3*d*d
        assert norm2(diff) <= 4*o*o*norm2(Z)
        assert norm2(Z)*(1-2*o)**2 <= norm2(Y)
        assert max(map(abs, Z))*(1-3*o) <= max(map(abs, Y))
        cases += 1
        for q, h in product(map(F, (-7, -2, -1, 0, 1, 2, 7)),
                            (F(1, 11), F(1, 3), F(1), F(5))):
            W = [q*z+h*dy for z, dy in zip(Z, diff)]
            assert mean(W) == (q-h)*d
            assert mean([w*v for w, v in zip(x, W)])-mean(W) == h*cy > 0
            witnessed += 1
            A = (abs(q)+3*o*h)*ymax/(1-3*o)
            assert h*ymax <= 1
            if 2*o*A >= 1:
                continue
            R = (1+o)*A/(1-2*o*A)
            assert abs(mean(W)) < F(1, 2) and abs(mean(W)) <= A
            C = [(v-mean(W))/(1+2*mean(W)) for v in W]
            z1 = o*(abs(q)+h)*ymax/(2*(1-2*o))
            assert abs(mean(W)) <= z1 < F(1, 2)
            assert ((abs(q)+2*o*h)*ymax+2*(1-o)*z1
                    <= R*(1-2*o)*(1-2*z1))
            assert mean(C) == 0 and max(map(abs, C)) <= R
            assert norm2(C)*(1-2*o*A)**2 <= (abs(q)+3*o*h)**2*norm2(Z)
            centered += 1
    assert cases and witnessed and centered
    print("PASS explicit rational regressions", cases, "profiles",
          witnessed, "nonzero old identity defects", centered, "new bounds")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    identities()
    finite()
