"""Rational constants for the V' < 1/4 branch.

Uses the r >= 15 row of review_local_mass.py.  No residual-layer
precision or sign test is imported.  The result is conditional on
the stated peeling rule (or the corresponding mass inequality).
"""
from fractions import Fraction as F
from review_local_mass import spec, up, ceil


def check():
    assert __debug__
    R=15
    c=spec(R)
    U,T,H=c['U'],c['T']*R*R,c['H']*R
    e,delta=c['e'],c['defect']
    cut,fall,f=F('.12'),F('.25'),F('.18')
    def mass(y):
        return y/(cut**2*(1-fall*y))
    def rho2(m):
        assert 0<=m<T
        return m/(T*(T-m))
    def basic(y,r2,r2B):
        assert 0<=r2<4
        return (up(y)+up(r2B)/4)**2/(1-r2/4)
    # W/B for low captured energy.
    sy=F('.60')
    r2=rho2(mass(sy))
    low=basic(sy,r2,r2/f**2)
    assert low<F('.88')
    # Large B would force W/B to be close to one.
    large=F('.16')
    m=mass(e)
    r2=rho2(m)
    big=basic(e,r2,r2/large)
    assert big<1 and (1-big)*large>delta/R**2
    assert 3-4*sy>0
    # The Cauchy split is needed only when y>sy and B<large.
    rho=F(3,4)*(1+up((F(3,4)+(3-4*sy)*large)/(U*T)))
    high=(rho+e/(2*U*(T-m))+(1+rho*rho)*r2/(16*f*f))/(1-r2/4)
    assert high<F('.88')
    print("PASS small variance preliminary W/B",ceil(low),ceil(big),ceil(high))

    # Re-apply the pointwise bound at shrinking B.  H^2=UC<=UT and
    # T<=1.90*N/(1-z/R^2)<1.91*N.
    assert F('1.90')/(1-c['z']/R**2)<F('1.91')
    coef=F('.88')
    for i in range(3):
        D=delta/(1-coef)
        B=D/R**2
        a=F(1,2)+F(3,2)*up((F(3,4)+3*B)/(U*T))
        h=B/(2*U)+up(D*up(F('1.91')/U**3)/(2*R)+B*a/U+(B/(2*U))**2)
        y=ceil((a+h)/2)
        assert y<=e
        m=mass(y)*min(1,B/f**2)
        coef=ceil(basic(y,rho2(m),mass(y)/(T*(T-m)*f**2)))
        assert coef<1
        print("PASS W/D_V",i+1,"B <=",ceil(B),"E/(U D_V) <=",y,"W/D_V <=",coef)
        if i==0:
            assert y<=F('.60') and coef<=F('.76')
    # At kappa=.215, d=.43, q=1/(4*kappa)-1, the global integer
    # quadratic majorant touches the floor and the adjacent parabola.
    k=F('.215')
    d=2*k
    q=1/(4*k)-1
    assert q/(1+q)==1-2*d
    assert F('.21')+(F(1,4)-F('.21'))*F('.35')**2<=k
    assert k+q*d*d==F(1,4)-(F(1,2)-d)**2
    assert delta/R**2<(F(1,2)-d)**2
    assert F('.76')*(1+q)<1-1/(2*H)
    print("PASS E max(.215, phi(P_X)) <= V' for r>=15, f0 in [.18,.21]")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check()
