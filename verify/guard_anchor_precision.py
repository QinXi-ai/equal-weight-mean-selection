"""Uniform onset via the fixed-size precision theorem, using rational enclosures."""
from fractions import Fraction as F

def bounds(l,h,shift=27):
    # x=1/sqrt(n) in [l,h], m=(1+3x+12x^2+2shift*x^3)/(2x^3).
    r0=12+2*shift*l
    r1=12+2*shift*h
    D0=1+3*l+l*l*r0
    D1=1+3*h+h*h*r1
    L0=1+l+l*l*r0
    L1=1+h+h*h*r1
    M0=1-h+l*l*r0
    M1=1-l+h*h*r1
    t=2*h/D0
    assert t<F(1,5)
    b=L0/(D1-2*l**3)
    a=1-2*t
    q=2*h*(1-l*l)/(D0-2*h**3)/a
    tau=2*t*(1-t)
    assert 2*tau*(1+q)<1 and h*h+q*q/(b*b)<1-h*h # beta/b^2 <= 2/n
    assert b>F(1,2)
    S=b-4*h*h*tau*(1+q)                     # S_min/n
    assert S>F(5,2)*h*h
    j=F(9,100)*(1-F(5,2)*h*h/S)**2
    Q0=L0*M0
    Q1=L1*M1
    # Lower bound on (1-B)/x^2 and B/x^2, no subtraction of near-equals.
    gap=(25+4*shift*l+l*l*(r0*r0-1)-2*h*Q1/D0)/((1-2*l**3/D1)*Q1)
    main=(1-h*h)**2/(Q1*h*h)
    extra=(1-l*l)**2*D1**2/(Q0**2*j)          # D_2/x^2
    amax=1-4*l/D1
    A=F(28,27)*main
    y=amax+F(1,2)
    # maximize extra*(y+v)^2-A*v^2 over -1/2<=v<=1/2
    half=F(1,2)
    v=half if A<=extra else min(half,extra*y/(A-extra))
    rhs=extra*(y+v)**2-A*v*v
    assert gap>0 and rhs<gap,(float(l),float(h),float(gap),float(rhs))
    return rhs/gap

def near_zero():
    # When x tends to zero the leading comparison is equality.
    h=F(1,1000)
    t=12+54*h
    assert 2*t-1+t*t*h*h<24
    assert 108-2*(1+24*h*h)>105
    assert 24*h*(25+104*h)<1
    assert F(28,27)*(1-h*h)**2>1+24*h*h
    d=3+h*t
    assert 2*d+d*d*h<F('6.04') and 4/(1+d*h)>F('3.9')
    assert 1/(1+d*h)-4*h*h>F('.97')
    assert 5/F('.97')<6 and 6*h*(1+F('6.1')*h)<F('.06')
    assert (1+F('6.1')*h)/F('.09')<12
    assert F('2.6')**2*h<F('.1') and 12*h*(1+h)<F('.05')
    # (1+6.1x)*(1-2.6x)^2 <= 1+x-12*x^2*(1+x), 0<=x<=h
    assert F('6.1')-2*F('2.6')+12*h*(1+h)<1
    assert F('2.6')**2*(1+F('6.1')*h)<2*F('2.6')*F('6.1')

def check():
    near_zero()
    assert F(317,1000)**2>F(1,10)
    n=3170
    val,i=max((bounds(F(i,10000),F(i+1,10000)),i) for i in range(10,n))
    print('PASS near zero and rational intervals',n-10,'worst left x',F(i,10000),'ratio display',float(val))
    assert val<1
    print('PASS for n>=10 and d+1>=n^(3/2)/2 + 3n/2 + 6sqrt(n) + 27')

if __name__=='__main__':
    check()
