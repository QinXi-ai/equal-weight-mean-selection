"""Regular simplex upper bound via a water-level tangent and one contrast."""
from fractions import Fraction as F
from collections import Counter
from guard_contrast import U,j


def coef(x):
    return F(24,5)+4*x+40*x*x


def bound(l,h):
    # m=(1+3x+r*x^2)/(2x^3), x=1/sqrt(n) in [l,h], h>0.
    r0,r1=coef(l),coef(h)
    D0,D1=1+3*l+r0*l*l,1+3*h+r1*h*h
    L0,L1=1+l+r0*l*l,1+h+r1*h*h
    M0,M1=1-h+r0*l*l,1-l+r1*h*h
    Q0,Q1=L0*M0,L1*M1
    t=2*h/D0
    if t>=F(1,4):return None
    b=L0/(D1-2*l**3)
    sig=2*h*(1-l*l)/(D0-2*h**3)/(1-2*t)
    if b<=F(1,2) or 4*t*(1-t)*(1+sig)>=1:return None
    if 2*h*h+sig*sig/(b*b)>=1:return None
    # tr(V)>bn-1
    inv=h*h/(b-h*h)
    if not 0<=inv<U:return None
    J=j(inv)
    gap=(2*r0+1+(r0*r0-1)*l*l-2*h*Q1/D0)/((1-2*l**3/D1)*Q1)
    if gap<=0:return None
    main=(1-h*h)**2/((1-2*l**3/D1)*Q1*h*h)
    extra=(1-l*l)**2*D1**2/(Q0*Q0*J)
    y=F(3,2)-4*l/D1
    half=F(1,2)
    # Maximum of extra*(y+v)^2-4*main*v^2 on [-1/2,1/2].
    v=half if extra>=4*main else min(half,extra*y/(4*main-extra))
    return (extra*(y+v)**2-4*main*v*v)/gap


def check():
    top=F(317,1000)
    assert top*top>F(1,10)
    todo=[(F(0),top,0)]
    levels=Counter()
    width=worst=0
    while todo:
        l,h,depth=todo.pop()
        v=bound(l,h)
        if v is not None and v<F(9999,10000):
            width+=h-l
            levels[depth]+=1
            worst=max(worst,v)
        else:
            assert depth<30,(l,h,None if v is None else float(v))
            t=(l+h)/2
            todo.extend([(l,t,depth+1),(t,h,depth+1)])
    assert width==top
    print('PASS water-level bound intervals',sum(levels.values()),
          'total length',width,'max depth',max(levels))
    print('ratio < 9999/10000, display',float(worst))
    print('n>=10, d+1>=n^(3/2)/2 + 3n/2 + (12/5)sqrt(n) + 2 + 20/sqrt(n)')


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    check()
