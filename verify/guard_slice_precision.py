"""Rational guard for the transition to a nonzero precision on a fixed slice."""
from fractions import Fraction as F

def upper(a,b,signed=False):
    # u=1/S in [a,b].  All constants in this file are rational.
    d=F(29,100)
    if signed:
        beta,R,L1,A,rho=F('1.004'),F('1.001'),F('2.02'),F(7,80),F('4.013')
    else:
        beta,R,L1,A,rho=F(1),F(1),F(2),F(9,100),F(4)
    j=lambda u:A*(1-F(5,2)*u)**2
    tau=max(beta*u+rho*j(u) for u in (a,b))  # convex quadratic
    assert tau<=F('.402') and d*(1-tau*d)>F(1,4)
    r=d*tau
    h=(1+d*b)/(1-d*j(a))
    c=5*A*(1-F(5,2)*a)
    f=F(5,2)*A*max(abs(F(15,2)*u-2) for u in (a,b))
    L=beta*(1+(beta*r+beta*L1*R*d*c*b*h)/(1-(2+beta)*r))
    return (tau*L*L+2*beta*L1*R*c*b*h*L+beta**3*R**2*c*c*b*h**3
            +beta**2*R*(c+f*b)*h*h)

def main():
    beta=F('1.004')
    eps=F(7,80)*F('.04')*(1+F('.29')/64)/(1-F('.29')*F(7,80))
    assert eps<F('.0038')<F('.062')**2
    assert 1/(1-F('.0038'))<=beta
    assert F('.112')**2*beta<F('.013')
    assert 2+F('.112')*beta*F('.062')<F('2.007')
    assert F('.112')*beta<F('.113')
    assert F('2.007')**2+F('.113')**2<F('2.02')**2
    n=1600
    for signed in [False,True]:
        worst,i=max((upper(F(i,4000),F(i+1,4000),signed),i) for i in range(n))
        print('signed',signed,'inverse-variance intervals',n,'worst u in',[F(i,4000),F(i+1,4000)])
        print('upper bound',worst,'display',float(worst))
        assert worst<(F(96,100) if signed else F(98,100))
    print('PASS fixed-slice precision: exact rational bounds')

if __name__=='__main__':
    main()
