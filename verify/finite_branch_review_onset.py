"""Integer identities and finite checks for the simplex onset exclusion.

Run python -B finite_branch_review_onset.py from the table directory.
No symbolic packages or numerical root approximations are needed.
"""
from math import isqrt
from finite_branch_review_audit import Poly


def identities():
    t,h,e = [Poly.var(i) for i in range(3)]
    n = t*t+2*h
    B = t*t+3*h-1
    M = t*B+e
    P = M*M-(n-1)*(n*n-t*t)
    L = 3*h*h-2*t*e
    J = 2*(h+1)*e-3*t*L
    K = 4*e*e-9*(h-1)*L
    assert P == e*e+2*t*B*e-h*h*(3*t*t+8*h-4)
    assert L*B-h*h*(h+1)-e*e == -P
    assert 4*t*J-(5*h+11)*L+3*K == 12*P
    assert (K*(4*t*t+9*h-9)-4*L*L-(3*h*h+18*h-45)*L-36*h*h
            == 36*(h-1)*P)
    assert 4*(h-1)*(h+1)**2-9*h*h == (h-2)*(4*h*h+3*h+2)
    H = h*h+L
    D = 2*e
    m = M-t*(n-1)
    Y = 4*h**3-3*h*H+2*e*e
    assert m*m-H*(n-1) == P
    assert (m-2*h)**2-(H-D)*(n-t) == P
    assert (m+2*h)**2-(H+D)*(n+t) == P
    assert H*(H*H-D*D)-Y*Y == -4*e*e*P
    assert m*(m*m-4*h*h)-Y*M == -(e+3*h*t)*P
    print('PASS residual identities and the arithmetic progression of three factors')


def signs():
    a,b = Poly.var(0),Poly.var(1)
    for neg in (0,1):
        k = a+1+neg
        t = k+b+1
        h = -k if neg else k
        B = t*t+3*h-1
        for c in (0,4):
            V = 4*h**3+c*t*t
            F = 64*t**6*h*h*(h+1)+(12*t*t*h*h-V)**2-16*V*t**4*B
            assert (0,0,0,0) in F
            assert all((x > 0) == (c == 0) for x in F.values())
            print('PASS sign', 'negative h' if neg else 'positive h',
                  'offset',c//4,'terms',len(F),'constant',F[0,0,0,0])


def small():
    found = []
    count = 0
    for k in range(1,100):
        for t in range(k+1,isqrt(k*k*(k+1)-1)+1):
            for h in (-k,k):
                n = t*t+2*h
                if n < 3:
                    continue
                assert (n+1+isqrt(n))//2 == (n+t)//2
                R = (n-1)*(n*n-t*t)
                count += 1
                if isqrt(R)**2 == R:
                    found.append((t,h,n))
    assert found == [(3,-2,5)]
    print('PASS strict interior, 1 <= |h| < 100, cases',count,'square triples',found)
    for t,h,n in ((1,1,3),(3,-2,5)):
        assert n == t*t+2*h and (n+1+isqrt(n))//2 == (n+t)//2
        R = (n-1)*(n*n-t*t)
        assert isqrt(R)**2 == R
    print('PASS exceptional budgets 3 and 5')


def nonzero():
    roots = []
    for l in range(13,20):
        D = 12*l*(l+15)*(l-9)
        z = isqrt(D)
        if z*z == D:
            k,r = divmod(9*l+z,3*l-36)
            if r == 0:
                roots.append((k,l))
                assert 4*l*l+(18*k+45-3*k*k)*l+36*k*k == 0
                assert isqrt(9*(k+1)*l)**2 != 9*(k+1)*l
    assert roots == [(35,15)]
    print('PASS exclusion of K = 0, auxiliary roots',roots)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    identities()
    signs()
    small()
    nonzero()
