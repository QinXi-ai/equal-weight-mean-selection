"""Outward rational bounds for the centre-adaptive mixed precision theorem.

Coordinates of the closed boxes are u=1/T, s=sigma/(1+sigma), t=abs(theta).
The code uses no floating point arithmetic.
"""
from fractions import Fraction as F
from math import isqrt
from sys import argv


CASES = {
    'A': (F(7,5), F(18), F(8), F(1,5), F(4,25), 40),
    'B': (F(3,2), F(35,2), F(5), F(13,100), F(4,25), 40),
    'C': (F(13,10), F(37,2), F(12), F(2,5), F(7,50), 40),
    'D': (F(17,10), F(33,2), F(7), F(1,4), F(2,5), 10),
    'E': (F(13,10), F(37,2), F(11), F(0), F(4,25), 40),
    'F': (F(5,4), F(75,4), F(15), F(0), F(7,50), 40),
    'G': (F(31,20), F(69,4), F(6), F(0), F(9,50), 40),
    'H': (F(17,10), F(33,2), F(7), F(0), F(2,5), 10),
}
P_VALUES = {'E':F(5),'F':F(7),'G':F(4),'H':F(7)}
ONE = F(1)
ZERO = F(0)
TARGET = F(999,1000)


def down(x):
    scale = 1 << 40
    return F(isqrt((x.numerator*scale**2)//x.denominator),scale)


def up(x):
    return down(x)+F(1,1<<40)


def lower_factor(a,B,C,L,ul,sl,sr,tl):
    # f0*(1-s)+L*s decreases with s for these rows.
    f0 = a+B*ul+C*tl*tl
    assert f0 >= L
    f = f0*(1-sr)+L*sr
    g = min(f0*(1-sl)+(L+1)*sl, f+sr)
    return f,g


def bound(params,box,P=ZERO,high=False):
    a,B,C,L,cap,K0 = params
    (ul,u),(sl,s),(tl,t) = box
    if high:
        # The high-s chart uses (w,s,t).  It covers the entire s>=1/2
        # range, including the corner where u -> 0 and s -> 1 together.
        wl,w = ul,min(u,1-tl*tl)
        ul,u = wl*(1-s)/s,min(F(1,5),w*(1-sl)/sl)
        if wl>w or ul>u:
            return ZERO
    else:
        # w = sigma/T <= 1-theta^2.
        if sl*ul > (1-sl)*(1-tl*tl):
            return ZERO
        w = 1-tl*tl
        if s<1:
            w = min(w,u*s/(1-s))
        wl = ul*sl/(1-sl)
    sw = up(w)
    su = up(u)
    m = 1+t
    if P:
        assert not L
        f0 = a+B*ul+C*tl*tl+P*wl
        assert f0>1
        g = f0*(1-s)+s
        j = 1/f0
        jq = 1/(f0+sl/(1-sl))
    else:
        f,g = lower_factor(a,B,C,L,ul,sl,s,tl)
        j = 1/(a+B*ul+C*tl*tl+L*sl/(1-sl))
        jq = 1/(a+B*ul+C*tl*tl+(L+1)*sl/(1-sl))
    tau = u+jq*m*m
    if tau>=1:
        return None
    rt = down(1-tau)
    if not rt:
        return None
    A = 1/(2*rt*(1+rt))
    charge = cap if K0*ul<=1 else cap/(K0*ul)
    chi = charge*(1-5*ul)
    h = min(5*u*charge,5*cap/K0)
    b = 1/(1-chi/4)
    Az = B*u+P*w
    root = up(Az**2+4*C*C*t*t*w)
    nz = m+j*sw*root
    d = up(s*(1-sl))/(2*g)
    my = su+d*m
    jy = su+d*nz
    mz = m+chi*b*(sw+s*m/(2*g))/2
    neg = chi*b*my**2
    qminus = min(ONE,s/g)
    kp = min(tau,u*(1+2*qminus)+jq*qminus*m*m)+(b-1)*neg
    km = 2*min((b-1)*tau,neg)
    cost_y = h*b*b*my*su/2
    cost_z = b*mz*(jq*jq*(sw*root+P*w*m)+L*m*s*(1-sl)/(g*g))
    den = 1-A*(kp/8+km+cost_y+cost_z)
    if den<=0:
        return None
    rho = B*w*j*j if P else s*max(ZERO,(1-sl)*B*u-L*sl)/(f*f)
    if rho>=1:
        return None
    ratio = (1+h/4)/(1-rho)
    # Monotone in both diagonal entries and in the absolute off-diagonal.
    v = (C-P)*(w if C>=P else wl)-L*sl/(1-sl)
    lam = max(B*u+C*w-L*sl/(1-sl),(Az+v+up((Az-v)**2+4*C*C*t*t*w))/2)
    gz = u+jq*nz*nz
    gres = w*j*j*(lam+P*sw*m)
    gy = b*(chi*jy*jy+h*jy*su)+u*h/4
    return (b/den)**2*(gz+ratio*(gres+gy))


def certify(name):
    params = CASES[name]
    P = P_VALUES.get(name,ZERO)
    assert params[0]+params[1]/5>=5 and params[4]<4
    if P:
        work = [(((ZERO,F(1,5)),(ZERO,F(1,2)),(ZERO,ONE)),0,False),
                (((ZERO,ONE),(F(1,2),ONE),(ZERO,ONE)),0,True)]
    else:
        work = [(((ZERO,F(1,5)),(ZERO,ONE),(ZERO,ONE)),0,False)]
    leaves = depth = excluded = 0
    upper = ZERO
    while work:
        box,k,high = work.pop()
        result = bound(params,box,P,high)
        if result is not None and result<TARGET:
            leaves += 1
            excluded += result==0
            upper = max(upper,result)
            depth = max(depth,k)
            continue
        assert k<64,(name,box,k,result)
        weights = (1,3,1) if high else (6,1,1)
        idx = max(range(3), key=lambda i:(box[i][1]-box[i][0])*weights[i])
        lo,hi = box[idx]
        mid = (lo+hi)/2
        for interval in [(lo,mid),(mid,hi)]:
            child = box[:idx]+(interval,)+box[idx+1:]
            work.append((child,k+1,high))
    print('PASS',name,'leaves',leaves,'excluded',excluded,'depth',depth,
          'bound <',F(int(upper*10**8)+1,10**8),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    for name in argv[1:] or CASES:
        certify(name)
