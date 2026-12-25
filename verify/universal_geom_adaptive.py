"""Closed rational boxes for a variance-dependent center penalty.

Uses outward bounds for square and fourth roots. No rounded value is
used to decide branch eligibility or to accept an interval.
"""
from fractions import Fraction as F
from universal_geom_centered import sqrt_floor, sqrt_ceil


ZERO,ONE = F(0),F(1)
PARAMS = (F(4,3),F(19,2),F(5),F(5,4),F(3,2),F(2,5))
TARGET = F(999,1000)


def upper(box,high,params):
    a,b,c,p,d,umax = params
    (xl,x),(tl,t),(sl,s) = box
    if high:
        wl,w = xl,x
        ul,u = xl*(1-s)/s,min(umax,x*(1-sl)/sl)
        if ul>u:
            return ZERO
    else:
        ul,u = xl,x
        wl,w = xl*sl/(1-sl),x*s/(1-s)
    w = min(w,1-tl*tl)
    if wl>w:
        return ZERO
    vl = wl+tl*tl
    vh = min(ONE,w+t*t)
    g = max(vl,min(F(1,2),vh))
    rs = sqrt_ceil(g*(1-g))
    C = (c-p)/(1+d*vl)
    Cmin = (c-p)/(1+d*vh)
    dt = d*t/(1+d*vl)
    pmax = p-Cmin*d*tl*tl/(1+d*vh)
    assert pmax>0
    power = sqrt_ceil(sqrt_ceil(u))
    low_power = sqrt_floor(sqrt_floor(ul))
    A = F(5,4)*b*u*power
    A2 = F(9,8)*A
    f = a+b*ul*low_power+Cmin*tl*tl+p*vl
    j = 1/f
    jq = (1-sl)/((1-sl)*f+sl)
    m = 1+t
    tau = u+jq*m*m
    if tau>=1:
        return None
    if f >= 4/(1-(u/(2-u))**2):
        return ZERO
    minus = s/((1-s)*f+s)
    rho = F(5,4)*b*power*w*j*j
    if rho>=1:
        return None
    rt = sqrt_floor(1-tau)
    if not rt:
        return None
    dmax = 1/(2*rt*(1+rt))
    sw = sqrt_ceil(w)
    ell = pmax*rs+2*C*t*sw
    r = sqrt_ceil(A*A+ell*ell)
    old = sqrt_ceil((A+pmax*w)**2+4*(C+pmax)**2*t*t*w)
    nz = m+j*sw*min(r,old)
    nz2 = min(nz*nz,m*m+j*j*w*r*r+2*j*sw*(A*sw+m*ell))
    kp = min(tau,u*(1+2*minus)+min(jq*minus,j/4)*m*m)
    cost = m*jq*jq*sw*r
    den0 = 1-dmax*(kp/8+cost)
    den = max(den0,1-dmax*(kp/2+cost)**2/(2*kp+8*(1-tau)*max(ZERO,den0)))
    if den<=0:
        return None
    lam = (A2+sqrt_ceil(A2*A2+ell*ell))/2+C*(sw+dt*rs)**2
    return (u+jq*nz2+w*j*j*lam/(1-rho))/(den*den)


def certify(params=PARAMS):
    a,b,c,p,d,umax = params
    assert 0<p<c<5*p and a>1 and b>0 and d>0 and 0<umax<1
    assert a+b*umax*sqrt_floor(sqrt_floor(umax))>=4/(1-(umax/(2-umax))**2)
    work = [(((ZERO,umax),(ZERO,ONE),(ZERO,F(1,2))),0,False),
            (((ZERO,ONE),(ZERO,ONE),(F(1,2),ONE)),0,True)]
    leaves = depth = excluded = 0
    maximum = ZERO
    while work:
        box,level,high = work.pop()
        result = upper(box,high,params)
        if result is not None and result<TARGET:
            leaves += 1
            if result == ZERO:
                excluded += 1
            depth = max(depth,level)
            maximum = max(maximum,result)
            continue
        assert level<65,(box,level,high,result)
        weights = (1,1,3) if high else (5,1,1)
        i = max(range(3),key=lambda k:(box[k][1]-box[k][0])*weights[k])
        lo,hi = box[i]
        mid = (lo+hi)/2
        for seg in ((lo,mid),(mid,hi)):
            work.append((box[:i]+(seg,)+box[i+1:],level+1,high))
    print('parameters',*(str(v) for v in params))
    print('PASS leaves',leaves,'excluded',excluded,'depth',depth,
          'bound <',F(int(maximum*10**8)+1,10**8),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    certify()
