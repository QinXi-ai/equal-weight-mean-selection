"""R7 with equal-tail polynomial and optional two one-sided edge checks.

The only change to the one-sided estimate at z_min=0 is omission of the
bound S**2/(4*z_min) on T*chi.  The independent bound T_top*chi_top remains.
"""
from contextlib import contextmanager
from fractions import Fraction
from inspect import getsource
from sys import argv
from types import FunctionType
import os


def ratio(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,fmin,sign=0):
    delta,lin,u,K=cold
    if K<k or R<=delta:return F(10**6)
    stats['calls']+=1
    Htop=sqrt(g.Utop*g.tup*g.ChiHi) if not g.stx else sqrt(g.Utop*min(g.tup*g.ChiHi,g.chiN[1]**2/(4*g.stx)))
    width=g.cut*(1-g.fall*y0)*sqrt(max(B1,g.f0*g.f0))/g.H
    base=max(F(0),g.etap-GL)
    X=min(X,hi(high*(base+width)/(g.kap+2*(base+width))))
    if not X:return F(10**6)
    gap=max(0,1-g.down_top-G-width)
    kapmax=2*g.down_top-1-g.b*g.stx/g.chiN[1]**2
    qlo=lo(la*gap/(kapmax+2*gap)*(1-2*R)/(1-R))
    Blo=lo(max(qlo,k/g.chiN[1]**3-X*E/(k-1)))
    cg=sqrt(E*g.Utop*z*B1/((k-1)*g.H**2*P))
    num=max(0,g.etap-GL+2*cg)
    Bhi=min(X,hi(high*num/(g.kap+2*num)))
    if not 0<=qlo<=Blo<=Bhi<=X:return F(10**6)
    x=min(X,(1+R)/(2*(1+2*R)))
    if 2*x*(1+R-x*(1+2*R))>1-Bhi/k:return F(10**6)
    mass=lo(k*(1-Bhi)/(1-Bhi/k))
    if mass<=4:return F(10**6)
    X0,neg,pos=envelopes(R,X,high,base,g.kap,delta,lin,u*fmin/Htop)
    d0=1-X-(1-2*X)*R
    d1=1-X+(1-2*X)*R
    top=R/d0
    bot=R/d1
    ez0=hi(E*(1-X)/(d0*(1-X+(1-2*X)*E/((K-1)*R))))
    if ez0>=1:return F(10**6)
    power=mass*root(root(mass))
    def one(minus,plus,q,ez):
        q=max(q,Bhi)
        scalar=hi((1-1/K)*(1-Blo/K)/(1-ez))
        ys=hi((1-1/K)*(1-Blo))
        dy=hi(ys*(q/(1-q)-qlo/(1-qlo))**2)
        ym=hi(ys*max(Bhi/(1-Bhi)-qlo/(1-qlo),q/(1-q)-Blo/(1-Blo))**2/k)
        xe=hi(ez/(1-ez))
        best=F(10**6)
        for aa,bb,pp,cc,k0 in ((F(5,3),8,2,F(1,3),10),(F(9,5),7,2,F(9,20),10),
                                (F(3,2),F(43,5),F(9,5),F(1,5),12)):
            c=aa+bb/power
            # Exact minimizer of c*max(|Z-l|)^2+5*l^2 on this interval.
            big=max(minus,plus)
            center=min(abs(minus-plus)/2,c*big/(c+5))
            val=c*(scalar*(big-center)**2+ym)+5*scalar*center**2+pp*xe/mass
            best=min(best,max(val,dy*max(1,k0/k)/(cc*(1-4/mass))))
        return hi(best)
    # For positive J, a shallower affine denominator lower bound can be used.
    dminus=1-X0-(1-2*X0)*R
    b=(d0+(1-2*X)*(R-delta)-dminus)/(R-delta)
    a=dminus+b*R
    ez=ez0
    if b>0:ez=min(ez,hi(E*a/(dminus*(a+b*E/((K-1)*R)))))
    first=one(min(neg,top),bot,X*(1+2*R)/(1+R),ez) if sign>=0 else 0
    if sign>0:return first
    if first>1:return first
    q=max(X*(1+2*delta)/(1+delta),X0*(1+2*R)/(1+R))
    second=one(top,min(pos,bot),q,ez0)
    if second<=1:stats['passed']+=1
    return max(first,second)


def run(engine,key,*spec):
    if engine!='default':os.environ['COLT_FRACTION']='1'
    from review_band7_geometry import Tail
    import guard_axis_shift as g
    import review_r8_signed as signed
    import review_band5_sign as sign
    import review_band5_weight as weight
    import review_r7_continuous as plain
    assert g is weight.g is sign.g
    assert getsource(ratio)==getsource(weight.ratio).replace(
        '    Htop=sqrt(','    Htop=sqrt(g.Utop*g.tup*g.ChiHi) if not g.stx else sqrt(')
    strong=FunctionType(ratio.__code__,vars(weight),ratio.__name__,ratio.__defaults__)
    old=signed.install,weight.ratio
    assert not hasattr(g,'sign_ratio')
    @contextmanager
    def install():
        with old[0]() as obj:
            geom=g.geometry_slices
            R,S=g.chiN
            tail=Tail(R,S,g.stx,g.stz,g.beta,g.truT,g.tup/S**2)
            g.geometry_slices=tail.adjusted(g,geom)
            weight.ratio=g.weight_ratio=strong
            g.sign_ratio=sign.sign_ratio
            try:yield obj
            finally:
                del g.sign_ratio
                g.geometry_slices=geom
                weight.ratio=old[1]
    try:
        signed.install=install
        plain.run(engine,key,*spec)
    finally:signed.install=old[0]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    run(*argv[1:])

