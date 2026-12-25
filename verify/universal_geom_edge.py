"""Certified upper ratios for the shifted linear-clique test in Section 23.

All parameters must be rational. The optional upper bound on k improves
the centered energy estimate. A return value None means hypotheses failed.
"""
from fractions import Fraction as F
from universal_geom_pair import CASES, sqrt_ceil


def rational(x):
    return F(int(x.numerator),int(x.denominator))


def bernstein_max(poly,left,right):
    a,b,c,d=poly
    def value(t):
        return a+t*(b+t*(c+t*d))
    def slope(t):
        return b+t*(2*c+t*3*d)
    x=value(left)
    y=value(right)
    h=(right-left)/3
    return max(x,y,x+h*slope(left),y-h*slope(right))


def quartic_max(poly,left,right):
    a,b,c,d,e=poly
    def value(t):
        return a+t*(b+t*(c+t*(d+t*e)))
    def slope(t):
        return b+t*(2*c+t*(3*d+t*4*e))
    x=value(left)
    y=value(right)
    h=(right-left)/4
    q=x+h*slope(left)
    r=y-h*slope(right)
    mid=(16*value((left+right)/2)-x-y-4*(q+r))/6
    return max(x,y,q,r,mid)


def ratios(k,M,R,E,kmax=None,integral=True):
    k,M,R,E=map(rational,(k,M,R,E))
    if kmax is not None:
        kmax=rational(kmax)
    if integral:
        k=F(-((-k)//1))
        if kmax is not None:
            kmax=F(kmax//1)
    if not (k>=2 and (kmax is None or k<=kmax) and
            0<=M<F(1,2) and 0<=R<F(1,2) and E>=0):
        return None
    t0=F(0) if kmax is None else 1/kmax
    t1=1/k
    alpha=1-M
    gamma=1-2*M
    dm=alpha-gamma*R
    dp=alpha+gamma*R
    q=M*(1+2*R)/(1+R)
    if M*(1+R)/(1-q*t1)>F(1,2):
        return None
    if not R:
        ez=F(0)
    else:
        ez=alpha*E/(dm*(alpha+gamma*E*t0/((1-t0)*R)))
    if ez>=1:
        return None
    xe=ez/(1-ez)
    x=((R/dm+R/dp)/2)**2/(1-ez)
    l=((R/dm-R/dp)/2)**2/(1-ez)
    dy=(q/(1-q))**2
    center=(R/dp-R/dm)/2
    assert 2*q<=1
    vertices=[]
    for m in (F(0),M):
        for v in (-R,R):
            den=1-m+(1-2*m)*v
            vertices.append(((v/den-center)**2/(1-ez),(1+v)/den))
    hroot=sqrt_ceil(sqrt_ceil(t1*(1-M*t1)/alpha))
    results={}
    for name,(a,B,C,P,cap,K,T0) in CASES.items():
        if alpha<=T0*t1*(1-M*t1):
            continue
        plus=minus=refined=F(0)
        for s in (alpha,F(1)):
            h=1-s
            # u=t*(1-h*t)/s <= t/s. The endpoint rule in s holds
            # for the exact 5/4 power, before the interpolation in t.
            coeff=B*sqrt_ceil(sqrt_ceil(t1/s))/s
            z=s*dy-h*x
            poly=(a*x+C*l,
                  a*z+(coeff-a)*x-C*l*(1+h)+P*xe/s,
                  (coeff-a)*z-coeff*x+C*l*h-P*xe*h/s,
                  -coeff*z)
            plus=max(plus,bernstein_max(poly,t0,t1))
            u=t1*(1-h*t1)/s
            minus=max(minus,dy*max(1,K*t1)*(1-t1)*s/(cap*(1-T0*u)))
            for y,w in vertices:
                z=s*(w-1/s)**2-h*y
                lam=B*hroot/s
                a0=a*y+C*l
                a1=a*z+lam*y-C*l*h
                a2=lam*(z-h*y)
                a3=-lam*h*z
                poly=(a0,a1-a0+P*xe/s,a2-a1-P*xe*h/s,a3-a2,-a3)
                refined=max(refined,quartic_max(poly,t0,t1))
        if a>=B*hroot*t1*(1-t1):
            plus=min(plus,refined)
        results[name]=(plus,minus)
    return results or None


def ratio(k,M,R,E,kmax=None,integral=True,split=True):
    results=ratios(k,M,R,E,kmax,integral)
    answer=None if not results else min(max(value) for value in results.values())
    if split and integral and (answer is None or answer>1):
        first=-((-rational(k))//1)
        last=first+max(1,first//2)
        if kmax is not None:
            last=min(last,rational(kmax)//1)
        if first<2 or last<first:
            return answer
        left=ratio(first,M,R,E,last,True,False)
        if left is None or left>1:
            return answer
        if kmax is not None and last>=rational(kmax)//1:
            return left
        right=ratio(last+1,M,R,E,kmax,True,False)
        if right is not None and right<=1:
            return max(left,right)
    return answer


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    for raw in [('10','.23','.30','.26'),('20','.23','.30','.26'),
                ('36.35','.2272','.3338','.2382'),('10','.25','.33','.25')]:
        args=tuple(map(F,raw))
        rows=ratios(*args)
        bound=ratio(*args)
        assert bound<1
        mode=min(rows,key=lambda name:max(rows[name]))
        print('k,M,R,E',*raw,'ratio <=',-((-bound*1000000)//1),'/1000000',
              mode if max(rows[mode])==bound else 'partition')
    print('PASS')
