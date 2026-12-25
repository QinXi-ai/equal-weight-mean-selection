"""Rational outer bounds after failure of the one-contrast test.

The three coordinates are alpha=1/r, z=N/n and the equivalent equal
profile's x=T'/N.  The threshold candidates for T, C, U, H, b, kappa
are lower bounds, the other candidates are upper bounds.  Vmax covers
both the variance V and the coefficient of the peak inequality.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from sys import argv

from guard_contrast import j


SCALE = 10**10
Vmax = F('10.72')
fields = "T C U H b kap g pair tau sig defect e".split()
lower_fields = set(fields[:6])
raw = {
    8:  ".797  .43 .17 .43 .29  .797 .58  .203 .047  .265 .19  .68 .91",
    9:  ".772  .46 .22 .53 .35  .819 .626 .181 .034  .240 .16  .60 .87",
    10: ".751  .49 .25 .60 .40  .834 .665 .166 .028  .215 .13  .55 .846",
    12: ".728  .51 .28 .70 .45  .858 .71  .142 .020  .185 .10  .51 .82",
    15: ".706  .53 .31 .78 .50  .884 .765 .116 .0135 .15  .075 .49 .805",
    18: ".692  .54 .32 .83 .525 .90  .80  .099 .0097 .13  .06  .47 .80",
    20: ".685  .55 .33 .85 .54  .91  .82  .089 .008  .115 .052 .46 .79",
    25: ".673  .56 .34 .89 .56  .927 .85  .073 .0053 .095 .04  .44 .78",
    30: ".666  .57 .35 .91 .57  .939 .875 .061 .0038 .08  .033 .42 .78",
}


def spec(R):
    caps = dict(zip(['z']+fields, map(F,raw[R].split()), strict=True))
    caps['Vmax'] = Vmax
    return caps


def floor(x):
    return F((x*SCALE)//1,SCALE)


def ceil(x):
    return -floor(-x)


def down(x):
    assert x>=0
    return F(isqrt((x*SCALE**2)//1),SCALE)


def up(x):
    return down(x)+F(1,SCALE)


@lru_cache(maxsize=8192)
def branch(a,h,z):
    """Upper bound for r*eta throughout [a,h] with N/n at least z.

    The selected neighboring integer has p/N within h^2/2 of y.
    Use a single tangent majorant of the square root. Its resulting
    polynomial numerator has explicit lower second derivative cv.
    """
    y = F('.63')-F('.58')*a+z*(F('.121')-a/5)/(1-(F('.86')-F('1.6')*a)*z)
    y = F(round(1000*y),1000)
    k = h*h/2
    lo,hi = y-k,y+k
    assert F('.54')<=lo<=hi<=F('.95')
    assert lo*SCALE>0 and lo*64>3 and hi*F('.8')<1 and 2*hi*h<1
    A=1+a**3
    def rad(p):
        D = A-2*a*p
        return p*D*((1-a*p)*(1-z*p)+p*D*z*z*a*a/4)
    q=up(rad(y))
    def major(p):
        return (p*p-a+p*z*a*(A-2*a*p)/2+(rad(p)+q*q)/(2*q))/(p-a*a)
    b2=-A*(a+z)-2*a+A*A*z*z*a*a/4
    b3=A*a*z+2*a*(a+z)-A*a**3*z*z
    b4=-2*a*a*z+a**4*z*z
    assert b3>=0>=b4
    cv=2-2*z*a*a+(b2+3*b3*lo+6*b4*hi*hi)/q
    return ceil(max(major(lo),major(hi))+max(0,-cv)*k*k/(2*(lo-a*a)))


def preliminary(R,zmax):
    # The branch expression is decreasing in both alpha and z.
    a,z,l,h=F(1,8),F('.8'),F('.54'),F('.95')
    assert -2*l+3*a*a<0 and 1-h*z-a*z*z/2>0
    assert a*up(h*(1+h*z*z*a*a/4))<l*(1-h*a-z*a*a/2)
    emax=(h+z*a/2+up((1+h*z*z*a*a/4)/l))/(1-a*a/l)
    assert -1+h*z/2+2*a*emax<0
    # WATER_ONSET_ZH.md, n>=10. Its RHS increases with n. Evaluate
    # at c*N, which is at least 64 and has 2+20/sqrt(c*N) <= 4.5.
    assert R>=8 and 0<zmax<=z
    c=1/zmax
    assert c*up(c)/2+3*c/(2*R)+F(12,5)*up(c)/R**2+(2+20*up(zmax)/R)/R**3<1
    assert R**3+1>9*3+10*9
    # Global bounds before imposing failure. The one-contrast route
    # needs splitting, so verify its prerequisites here.
    eta=max(F(i+1,32*R)*branch(F(i,32*R),F(i+1,32*R),F(0))
            for i in range(32))
    assert branch(F(0),F(1,R),F(0))<=F('1.90')
    beta=zmax/R**2
    b=1-eta
    theta=eta/(1-beta)
    sig=eta/(1-2*theta)
    assert b>F('.80') and theta<F(1,4)
    assert 4*theta*(1-theta)*(1+sig)<1 and beta+sig*sig<b*b
    assert b-beta>0 and beta/(b-beta)<F(7,10)
    assert (eta+sig)**2<4*b*b*j(beta/(b-beta))
    # SHARED_LAYERS §2 uses l<theta. This always follows by monotonicity
    # of l(3-2l)/(1+2l) and its strict excess over 2*theta*(1-theta).
    return eta


def exclude(h,z,l,r,E,u,b,J):
    """Positive Bernstein coefficients exclude a whole x segment.

    x is T'/N. The quartic is the necessary failed direction test at
    the equal surrogate, multiplied by (1-2*h*x)^2*(1-z*x)^2.
    """
    if r*z>=1:
        return False
    def poly(t,deriv=False):
        A=1-2*h*t
        H=1-z*t
        D=E-u*t
        B=E*A*H+z*t*D
        if not deriv:
            return b*(A*H)**2-t*D**2*H-h*h*B**2/(4*b*J)
        Q=-2*h*H-z*A
        return (2*b*A*H*Q-D**2*H+2*t*u*D*H+t*D**2*z
                -h*h*B*(E*Q+z*D-z*t*u)/(2*b*J))
    g0=poly(l)
    if g0<=0:
        return False
    g4=poly(r)
    if g4<=0:
        return False
    g1=g0+poly(l,True)*(r-l)/4
    g3=g4-poly(r,True)*(r-l)/4
    return g1>0 and g3>0 and 16*poly((l+r)/2)>g0+g4+4*(g1+g3)


def box(a,h,x,z,l,r,caps):
    E=branch(a,h,x)
    beta=z*h*h
    u=1-beta
    b=1-h*E
    kap=u-2*h*E
    assert 0<h<=F(1,8) and 0<kap<b and b>beta
    assert beta/(b-beta)<F(7,10)
    J=floor(j(beta/(b-beta)))
    assert J>0
    if l>=E/u or l*x>=1:
        return {}
    r=min(r,E/u)
    if exclude(h,z,l,r,E,u,b,J):
        return {}
    if l<caps['T']:
        return 'T'
    assert 1-2*h*r>0
    chi=1-l*x
    chi0=1-r*z
    arg=r if x==0 else max(l,min(r,1/(2*x)))
    cmax=arg*(1-arg*x)
    # w=r_real*g(T'/d)/(1-z_real*T'/N).
    w=E
    if l*z<1:
        w=min(w,(E-u*l)/(1-l*z))
    w=ceil(w/(1-2*h*r))
    sigs=w*min(1,r*z)
    if chi0>0:
        sigs=min(sigs,z*up(r/chi0))
    sigs=ceil(sigs)
    deficit=ceil(h*h*(E+sigs)**2/(4*b*J))
    B=b-deficit
    if cmax*w*w<=B:
        return {}
    if chi0<=0 or B<=0:
        return 'lo'
    L=floor(max(B/b,B/(cmax*w*w)))
    assert 0<L<=1
    sig0=floor(x*down(l*L*B/chi))
    Elow=floor(u*l+(1-2*h*r)*down(B*chi0/r))
    bmax=1-a*Elow
    # x_true = T/N <= T'/N + dx by conservation of water mass.
    dx=ceil((1-L)*up(chi/l)*(1-2*a*l)/(u+2*a*sig0))
    rmax=r+dx
    C=floor(min(l*(1-l*z),rmax*(1-rmax*z)))
    if C<caps['C']:
        return 'C'
    sig=h*sigs
    tau=h*(E+sigs)/(u+2*h*sigs)
    ell=floor(a*(Elow+sig0)/(1+2*a*sig0)/3)
    assert 0<=ell<F(1,2)
    # V+d_v=4 b C(1-F) uses coefficient 4 even when the heterogeneity
    # ratio is smaller than 3.  The sharper ratio helps V alone.
    peak=ceil((F(3,2)-ell)**2/J)
    assert l/h**2>peak/b
    V=ceil(peak/(1+2*ell+peak*x*a*a/(bmax*chi)))
    U=floor(max(B*L*(1-z*dx/chi0)/(1+dx/l),b-V*h*h/C))
    if U<caps['U']:
        return 'U'
    H=down(C*U)
    g=h*max(E,sigs)
    pair=beta+g*g
    k0=floor(b*l+kap*l*l*a/(1-2*a*l)-h*h/2)
    assert k0>h*h and H>2*h
    defect=max(F(0),1/k0-(1-h*h/k0)*l*l/(1-2*a*l))/4
    e=max(F(3,4),(F(3,2)-ell)/2*(1+h*up(F(3,4)/(U*l))))
    val=dict(T=l,C=C,U=U,H=H,b=b,kap=kap,g=g,pair=pair,tau=tau,sig=sig,
             defect=defect,e=e,Vmax=peak)
    for name,q in val.items():
        if name in lower_fields:
            if q<caps[name]:
                return name
        elif q>caps[name]:
            return name
    # Useful additional upper bounds, separately rounded.
    val.update(G=h*up(bmax*chi/l),S=rmax*z,bet=beta,dx=dx)
    return val


def verify(R,caps=None):
    assert __debug__
    if caps is None:
        caps=spec(R)
    za=caps['z']
    T=caps['T']
    eta=preliminary(R,za)
    todo=[(F(0),F(1,R),F(0),za,l,r,0) for l,r in ((F(0),T),(T,F(2)))]
    seen=passed=excluded=depth=0
    volume=F(0)
    limits={}
    errs=Counter()
    while todo:
        a,h,x,z,l,r,d=todo.pop()
        seen+=1
        v=box(a,h,x,z,l,r,caps)
        if isinstance(v,dict):
            volume+=(h-a)*(z-x)*(r-l)
            depth=max(depth,d)
            passed+=int(bool(v))
            excluded+=int(not v)
            for name,y in v.items():
                assert isinstance(y,F),(name, y, type(y))
                if name in lower_fields:
                    limits[name]=min(limits.get(name,10),floor(y))
                else:
                    limits[name]=max(limits.get(name,0),ceil(y))
            continue
        errs[v]+=1
        assert d<52,(R,v,a,h,x,z,l,r,d)
        weights=(8*(h-a),z-x,(r-l if l>=T else 0))
        i=max(range(3),key=weights.__getitem__)
        if i==0:
            m=(a+h)/2
            todo.extend([(a,m,x,z,l,r,d+1),(m,h,x,z,l,r,d+1)])
        elif i==1:
            m=(x+z)/2
            todo.extend([(a,h,x,m,l,r,d+1),(a,h,m,z,l,r,d+1)])
        else:
            m=(l+r)/2
            todo.extend([(a,h,x,z,l,m,d+1),(a,h,x,z,m,r,d+1)])
    assert passed and volume==2*za/R and seen+2==2*(passed+excluded)
    assert eta<F(1,5)
    print("PASS r >=",R,"dimension",R**3,"boxes",passed+excluded,
          "excluded",excluded,"depth",depth,"volume",volume,flush=True)
    print("bounds per 1e6", {k:(int((v*10**6)//1) if k in lower_fields
                               else -int((-v*10**6)//1)) for k,v in limits.items()},
          flush=True)
    return limits


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for R in (list(map(int,argv[1:])) or sorted(raw)):
        verify(R)
