"""Outward rational proof of the centered single-direction criterion."""
from fractions import Fraction as F
from math import isqrt


PARAMS = (F(7,5), F(7), F(9,2), F(9,5), F(5,12))
TARGET = F(999,1000)
ONE = F(1)
ZERO = F(0)


def sqrt_floor(x):
    return F(isqrt((x.numerator << 96)//x.denominator), 1 << 48)


def sqrt_ceil(x):
    return sqrt_floor(x)+F(1,1 << 48)


def upper(box,high,params):
    a,b,c,p,umax = params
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
    f = a+b*ul+c*tl*tl+p*wl
    if f >= 4/(1-(u/(2-u))**2):
        return ZERO
    j = 1/f
    jq = (1-sl)/((1-sl)*f+sl)
    minus = s/((1-s)*f+s)
    m = 1+t
    tau = u+jq*m*m
    rho = b*w*j*j
    if tau>=1 or rho>=1:
        return None
    rt = sqrt_floor(1-tau)
    if not rt:
        return None
    d = 1/(2*rt*(1+rt))
    sw = sqrt_ceil(w)
    v = max(wl+tl*tl,min(w+t*t,F(1,2)))
    ell = p*sqrt_ceil(v*(1-v))+2*(c-p)*t*sw
    r = sqrt_ceil((b*u)**2+ell*ell)
    old = sqrt_ceil((b*u+p*w)**2+4*c*c*t*t*w)
    nz = m+j*sw*min(r,old)
    kp = min(tau,u*(1+2*minus)+min(jq*minus,j/4)*m*m)
    den = 1-d*(kp/8+m*jq*jq*sw*r)
    if den<=0:
        return None
    lam = (b*u+r)/2+(c-p)*w
    return (u+jq*nz*nz+w*j*j*lam/(1-rho))/(den*den)


def certify(params=PARAMS):
    a,b,c,p,umax = params
    assert 0<p<=c and a>1 and b>0 and 0<umax<1
    assert a+b*umax>=4/(1-(umax/(2-umax))**2)
    assert all(u+1/(a+b*u)+1/c<1 for u in (ZERO,umax))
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
