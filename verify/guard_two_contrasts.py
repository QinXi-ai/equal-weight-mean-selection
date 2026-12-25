"""Exact interval proof for two signed rank-one updates on a fixed-size slice."""
from fractions import Fraction as F
from functools import lru_cache
from guard_contrast import U, root


# Multiplier, bound k max y_i^2, and denominator floor for that bound.
CASES = (
    (F(22,25), F(1,10), 1),
    (F(43,50), F(1,4), 20),
    (F(4,5), F(2,5), 20),
    (F(18,25), F(1,2), 12),
    (F(67,100), F(3,4), 22),
    (F(3,5), F(1), 20),
)


def coef(u, a):
    t = U-u
    return a*t*t*(F(1,2)-3*t/4+t*t)


@lru_cache(None)
def scalar(l, h, case):
    a, om, k = case
    t = U-l
    j = coef(l, a)
    c = a*t*(1-9*t/4+4*t*t)
    v = max(U-h, min(t, F(3,16)))
    dc = a*(1-9*v/2+12*v*v)
    assert dc > 0 and 0 <= coef(h,a) <= j and k >= 1
    f = max(0, c-l*dc/2)
    e = om*min(h,F(1,k))
    L0 = om*(1+2*h/3)/max(1,k*l)
    if j*L0 >= 1:
        return None
    b = 1/(1-j*L0)
    r = b*h/(1-h/4)+4*j
    if r >= 1:
        return None
    d = 1/(4-r)
    A = d/(1-r/2)
    return j, c, f, e, L0, b, r, d, A


def upper(l, h, x, y, case):
    data = scalar(l,h,case)
    if data is None:
        return None
    j,c,f,e,L0,b,r,d,A = data
    m = 1+root(1-x)
    q = b*h/(b*h+coef(h,case[0])*x)
    H = 1+2*d*h
    if l>0:
        v = j*y*H
        H = 1+d*h*(1+v/(l+v))
    z = root(j*L0)/2
    if l>0:
        z = min(z,j*q*H*root(y*e)/l)
    v = 2*root(e)+m*z
    Y = b*v
    Z = q*m+Y*z
    pos = b*h+m*m*j*q
    neg = j*b*v*v
    gap = 1-A*((pos+(b-1)*neg)/8+2*neg)
    if gap <= 0:
        return None
    L = b*(1+A*b*c*h*root(H)*(q*Z*root(y)+Y*root(e)))/gap
    return ((pos+neg)*L*L + 2*b*c*h*root(H)*(Z*root(y)+Y*root(e))*L
            + b**3*c*c*H*H*h*(q*y*y+e*e)
            + (c+h*f)*(y+e)*H*b*b)


def verify(case):
    assert __debug__
    todo = [(F(0),U,F(0),F(1),0)]
    area = worst = count = depth = 0
    while todo:
        l,h,x,y,t = todo.pop()
        val = upper(l,h,x,y,case)
        if val is not None and val < F(999,1000):
            area += (h-l)*(y-x)
            count += 1
            depth = max(t,depth)
            worst = max(worst,val)
            continue
        assert t<48,(l,h,x,y,t,case,val)
        if 4*(h-l) >= y-x:
            w = (l+h)/2
            todo.extend([(l,w,x,y,t+1),(w,h,x,y,t+1)])
        else:
            w = (x+y)/2
            todo.extend([(l,h,x,w,t+1),(l,h,w,y,t+1)])
    assert area == U
    print('PASS', *case, 'limit', coef(F(0),case[0]), 'boxes', count,
          'depth', depth, 'area', area, 'upper < .999',float(worst),flush=True)
    return count


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    print('PASS two signed contrasts, boxes',sum(map(verify,CASES)))
