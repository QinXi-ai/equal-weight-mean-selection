"""Exact adaptive-box proof for the two inverse directions in Section 23.

The positive direction pays a power 5/4 in the reciprocal diagonal mass.
The negative direction fades to zero at total diagonal mass 4.
"""
from fractions import Fraction as F
from universal_geom_centered import sqrt_floor, sqrt_ceil


ZERO,ONE=F(0),F(1)
CASES={
    'A': (F(5,3),F(8),F(5),F(2),F(1,3),F(10),F(4)),
    'B': (F(9,5),F(7),F(5),F(2),F(9,20),F(10),F(4)),
    'C': (F(3,2),F(43,5),F(5),F(9,5),F(1,5),F(12),F(4)),
    'D': (F(7,5),F(183,20),F(5),F(7,4),F(3,20),F(12),F(4)),
    'E': (F(4,3),F(19,2),F(5),F(17,10),F(1,16),F(12),F(4)),
}
TARGET=F(999,1000)


def upper(box,high,params):
    a,B,C,P,cap,K0,T0=params
    (xl,x),(tl,t),(sl,s)=box
    if high:
        wl,w=xl,x
        ul,u=xl*(1-s)/s,min(1/T0,x*(1-sl)/sl)
        if ul>u:
            return ZERO
    else:
        ul,u=xl,x
        wl,w=xl*sl/(1-sl),x*s/(1-s)
    w=min(w,1-tl*tl)
    if wl>w:
        return ZERO
    vl=wl+tl*tl
    vh=min(ONE,w+t*t)
    g=max(vl,min(F(1,2),vh))
    rs=sqrt_ceil(g*(1-g))
    power=sqrt_ceil(sqrt_ceil(u))
    low_power=sqrt_floor(sqrt_floor(ul))
    A=F(5,4)*B*u*power
    A2=F(9,8)*A
    f=a+B*ul*low_power+C*tl*tl+P*wl
    j=1/f
    jq=(1-sl)/((1-sl)*f+sl)
    m=1+t
    tau=u+jq*m*m
    if tau>=1:
        return None
    minus=s/((1-s)*f+s)
    rho=F(5,4)*B*power*w*j*j
    if rho>=1:
        return None
    rt=sqrt_floor(1-tau)
    if not rt:
        return None
    dmax=1/(2*rt*(1+rt))
    sw=sqrt_ceil(w)
    su=sqrt_ceil(u)
    ell=P*rs+2*(C-P)*t*sw
    r=sqrt_ceil(A*A+ell*ell)
    old=sqrt_ceil((A+P*w)**2+4*C*C*t*t*w)
    nz=m+j*sw*min(r,old)
    nz2=min(nz*nz,m*m+j*j*w*r*r+2*j*sw*(A*sw+m*ell))
    nz=min(nz,sqrt_ceil(nz2))
    chi=cap*(1-T0*ul)/max(ONE,K0*ul)
    h=cap*T0*min(u,1/K0)
    b=1/(1-chi/4)
    ds=sqrt_ceil(min(jq*minus,j/4))/2
    my=su+ds*m
    ny=su+ds*nz
    mz=m+chi*b*(sw+minus*m/2)/2
    neg=chi*b*my*my
    kp=min(tau,u*(1+2*minus)+min(jq*minus,j/4)*m*m)+(b-1)*neg
    km=2*min((b-1)*tau,neg)
    cost=km+b*mz*jq*jq*sw*r+h*b*b*my*su/2
    den0=1-dmax*(kp/8+cost)
    den=max(den0,1-dmax*(kp/2+cost)**2/(2*kp+8*(1-tau)*max(ZERO,den0)))
    if den<=0:
        return None
    lam=(A2+sqrt_ceil(A2*A2+ell*ell))/2+(C-P)*w
    ratio=(1+h/4)/(1-rho)
    gy=b*(chi*ny*ny+h*ny*su)+u*h/4
    return (u+jq*nz2+ratio*(w*j*j*lam+gy))*(b/den)**2


def certify(name):
    params=CASES[name]
    a,B,C,P,cap,K0,T0=params
    assert T0>=F(5,2) and K0>=T0 and 0<cap<4
    assert 0<cap<=F(16,5)*(1-F(5,4)/T0)**5
    assert a>1 and B>0 and C>=P>=F(5,4) and C>=5
    assert a-F(4,3)>=max(ZERO,F(19,2)-B)/(T0*sqrt_floor(sqrt_floor(T0)))
    work=[(((ZERO,1/T0),(ZERO,ONE),(ZERO,F(1,2))),0,False),
          (((ZERO,ONE),(ZERO,ONE),(F(1,2),ONE)),0,True)]
    leaves=depth=excluded=0
    maximum=ZERO
    while work:
        box,level,high=work.pop()
        result=upper(box,high,params)
        if result is not None and result<TARGET:
            leaves+=1
            if result==ZERO:
                excluded+=1
            depth=max(depth,level)
            maximum=max(maximum,result)
            continue
        assert level<65,(box,level,high,result)
        weights=(1,1,3) if high else (5,1,1)
        i=max(range(3),key=lambda k:(box[k][1]-box[k][0])*weights[k])
        lo,hi=box[i]
        mid=(lo+hi)/2
        for seg in ((lo,mid),(mid,hi)):
            work.append((box[:i]+(seg,)+box[i+1:],level+1,high))
    print('parameters',name,*(str(v) for v in params))
    print('PASS leaves',leaves,'empty',excluded,'depth',depth,
          'bound <',F(int(maximum*10**8)+1,10**8),flush=True)


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    for name in sys.argv[1:] or CASES:
        certify(name)
