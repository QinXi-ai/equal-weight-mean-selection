"""Rational interval certificate for the positive covariance correction.

The rectangle coordinates are x = 5/(4 T), m = (1+sqrt(1-4 w))/2.
"""
from fractions import Fraction as F
from math import isqrt


def sqrt_down(x):
    scale = 1 << 48
    return F(isqrt(x.numerator*scale**2//x.denominator),scale)


def bound(lo,hi,u,v):
    assert 0 <= lo < hi <= 1 and F(1,2) <= u < v <= 1
    inv_t = F(4,5)*hi
    root = sqrt_down(1-inv_t)
    A = 1/(2*root*(1+root))
    y = 1-lo
    w = u*(1-u)
    sw = sqrt_down(w)+F(1,1<<48)
    c = F(16,5)*y**5
    h_max = F(16,5)*y**4*max(abs(1-6*lo),abs(1-6*hi))
    h_neg = F(16,5)*y**4*max(0,6*hi-1)
    b = 1/(1-c*w)
    g = (1+(b-1)*c*b*v*v)/8+2*(b-1)+h_max*b*b*v*sw
    den = 1-A*inv_t*g
    if den <= 0:
        return None
    L = b/den
    delta = F(16,5)*y**3*max(0,6*hi-1)*(1+4*hi)
    loss = 48*y**3*hi**2
    return L**2*inv_t*(1+(1+h_neg*w)*b*(c*v*v+w*delta)+w*loss)


def certify():
    if not __debug__:
        raise RuntimeError('Do not run with -O')
    work = [(F(0),F(1),F(1,2),F(1),0)]
    leaves = depth = 0
    upper = F(0)
    while work:
        a,b,c,d,k = work.pop()
        value = bound(a,b,c,d)
        if value is not None and value < F(999,1000):
            leaves += 1
            upper = max(upper,value)
            depth = max(depth,k)
            continue
        assert k < 40,(a,b,c,d,value)
        if (b-a)*4 >= d-c:
            m = (a+b)/2
            work.extend([(a,m,c,d,k+1),(m,b,c,d,k+1)])
        else:
            m = (c+d)/2
            work.extend([(a,b,c,m,k+1),(a,b,m,d,k+1)])
    print('PASS exact positive covariance guard',leaves,'rectangles, maximum depth',depth)
    print('upper bound <',F(int(upper*10**8)+1,10**8))
    for k in [14,15,16,20,40,100]:
        assert F(16,5)*(1-F(5,4*k))**5 > 2
    print('PASS 2/T at T>=14 by monotonicity')


if __name__ == '__main__':
    certify()
