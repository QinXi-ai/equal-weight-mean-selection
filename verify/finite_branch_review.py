"""Integer envelope lookup using the cubic in the branch index.

The search does not form the adjacent resultant or enumerate branch values.
Use finite_branch_review_audit.py for an independent all-branch test.
The root triples represent X = d*n*E, not E itself.
"""
from math import isqrt


def onset(n):
    if type(n) is not int or n < 2:
        raise ValueError('n must be at least two')
    if n == 2:
        return 3, 1, True
    p = (n+1+isqrt(n))//2
    q = (n-1)*p*(n-p)
    a = isqrt(q)
    return n+p-1+a+int(a*a<q), p, a*a == q


def root(d,n,j):
    """Scaled smaller root (b - sqrt(q))/c."""
    if n == 1:
        assert j == 0
        return d,0,1
    if j == 1:
        return d*n,0,2*n-1
    assert 2 <= j <= min(n,d//2)
    a = n*(j-1)
    b = j*(2*n*(d-j)-(d-2*j+1))
    c = n*j*(d-j)*(d-j+1)
    return b,b*b-4*a*c,2*a


def linear(x,m,k):
    """Exact sign of m*X-k for a scaled radical X."""
    if m < 0:
        return -linear(x,-m,-k)
    b,q,c = x
    v = m*b-c*k
    if v < 0:
        return -1
    u = v*v-m*m*q
    return (u > 0)-(u < 0)


def tests(d,n,j):
    """Signs of Delta h_j(X_j) and X_j^2 - j(j+1)(j+2)."""
    b,q,r = x = root(d,n,j)
    assert j >= 2
    a = n*(j-1)
    c = n*j*(d-j)*(d-j+1)
    h = j*(j+1)
    return (linear(x,b+2*(n-1)*(j-1)*h,c+2*a*(d-j)*h),
            linear(x,b,c+a*h*(j+2)))


def winners(d,n,trace=None):
    """All maximizing legal branch indices of the manuscript envelope."""
    if type(d) is not int or type(n) is not int or min(d,n) < 1:
        raise ValueError('d and n must be positive integers')
    if n == 1:
        return (0,)
    if d < 4:
        return (1,)
    if n == 2:
        return (2,)
    # If n is too large for the regular branch, no square root is needed.
    if d >= 2*n:
        T,p,tied = onset(n)
        if d >= T:
            return (p,n) if d == T and tied else (n,)
    if d < 6:
        return (2,)
    if d < 12:
        # Only 2,3 can remain. X_2 is to the left of the upper root at 3.
        s,_ = tests(d,n,2)
        return (2,) if s < 0 else (3,) if s > 0 else (2,3)
    lo,hi = 2,min(n-1,d//3)
    while lo < hi:
        mid = (lo+hi)//2
        a,b = tests(d,n,mid)
        if trace is not None:
            trace.append((lo,hi,mid,a,b))
        if a > 0 and b > 0:
            lo = mid+1
        else:
            hi = mid
    a,_ = tests(d,n,lo)
    assert a <= 0
    return (lo,lo+1) if a == 0 else (lo,)


def adjacent_family(t):
    if type(t) is not int or t < 2:
        raise ValueError('t must be an integer at least two')
    p = 2*t*t-1
    return 2*p+4*t**3-3*t,2*p,p


def last_winner(n):
    """The unique maximizing branch in dimension T_n - 1 for n >= 3."""
    if type(n) is not int or n < 3:
        raise ValueError('n must be an integer at least three')
    _,p,_ = onset(n)
    v = 2*p-n-1
    a = n-v*v
    assert 1 <= a < 4*v+4 and a % 2 == 1
    skip = (n == 19 or (a == 1 and v % 4 != 1)
            or (a == 3 and v >= 9 and v % 4 == 1))
    return p-int(skip)


def staircase_representative(n,p):
    """Return a pre-onset integer dimension where p is the unique winner."""
    if type(p) is not int or not 2 <= p <= last_winner(n):
        raise ValueError('p is not a pre-onset adjacent-layer winner')
    T,k,_ = onset(n)
    if p == k:
        return T-1
    if n < 6:
        return 4 if p == 2 else 9
    q = 2*n*p*p*(8*n*p-8*p*p-n)
    return ((5*n-2*p)*p-2*n+isqrt(q-1))//(2*n)


def below(d,n,k):
    """Compare H_n(k) < d by squaring only after the right sign check."""
    y = 2*n*(d+1)-(5*n-2*k)*k
    return y > 0 and y*y > 2*n*k*k*(8*n*k-8*k*k-n)


def quartic_candidates(d,n):
    """One or two consecutive legal branches before the simplex onset."""
    assert n >= 3 and d >= 4
    assert d < 2*n or d < onset(n)[0]
    last = min(d//2,18*n//25)
    lo,hi = 1,last+1
    while lo < hi:
        k = (lo+hi)//2
        if below(d,n,k):
            lo = k+1
        else:
            hi = k
    return tuple(k for k in (lo-1,lo) if 2 <= k <= min(n,d//2))


def quartic_winners(d,n):
    if type(d) is not int or type(n) is not int or min(d,n) < 1:
        raise ValueError('d and n must be positive integers')
    if n == 1:
        return (0,)
    if d < 4:
        return (1,)
    if n == 2:
        return (2,)
    if d >= 2*n:
        T,p,tied = onset(n)
        if d >= T:
            return (p,n) if d == T and tied else (n,)
    options = quartic_candidates(d,n)
    if len(options) == 1:
        return options
    i,j = options
    # F_j(X_i) has the correct sign for this comparison only when X_i
    # lies to the left of the larger root. Test the vertex first.
    top = root(d,n,i)
    b,_,twice_a = root(d,n,j)
    if linear(top,twice_a,b) >= 0:
        return (i,)
    a,_ = tests(d,n,i)
    return (i,) if a < 0 else (j,) if a > 0 else (i,j)


def main():
    import argparse
    from fractions import Fraction
    parser = argparse.ArgumentParser()
    parser.add_argument('d',type=int)
    parser.add_argument('n',type=int)
    opts = parser.parse_args()
    d,n = opts.d,opts.n
    history = []
    answer = winners(d,n,history)
    assert answer == quartic_winners(d,n)
    if n >= 3 and d >= 4 and (d < 2*n or d < onset(n)[0]):
        print('quartic candidates',quartic_candidates(d,n))
    a,q,c = root(d,n,answer[0])
    c *= d*n
    t = isqrt(q)
    text = str(Fraction(a-t,c)) if t*t == q else f'({a}-sqrt({q}))/{c}'
    print('E',d,n,'=',text,'winners',answer,'bisections',len(history))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
