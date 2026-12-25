"""Centered edge norms, a one-sided mass bound, and a two-point energy envelope."""
from sys import argv
from collections import Counter
from anchor_rational import F,sqrt,root,hi,lo
import review_band5_single as single

g=single.g
stats=Counter()


def bounds(L,L2,M,f,high,P,o,z,ratio,y0,R,E,m0):
    u=hi(g.cut*(1-g.fall*y0)*sqrt(max(F(1),ratio)))
    if hasattr(g,'vertex_limit'):u=g.vertex_limit(u)
    v=hi(g.Utop*z*ratio/P)
    gap=1-2*o
    bar=hi(min(o*sqrt(v)/(2*gap),v*f/(P*g.H*g.kap*gap**2)))
    b=2*(L+M)*bar
    den=gap*(1-b)
    if den<=0:return R,E,None
    delta=hi((2*o*M*u+b)/den)
    lin=hi(L*u/den)
    R=min(R,hi(lin+delta))
    K=F((high*(g.tup-g.U*m0))//1)
    if K<2:return R,E,None
    E=min(E,hi(((L2+2*o*M*sqrt(high))/den)**2*g.Utop*z*ratio*(1-1/K)))
    return R,E,(delta,lin,u,K)


def envelopes(R,X,high,base,kap,delta,lin,diff):
    X0=min(X,hi(high*base/(kap+2*base)))
    u=v=F(0)
    # On side -J, x_i decreases when |Y_i| grows.
    for j in range(6):
        gap=max(F(0),base-F(j,6)*diff)
        x=min(X0,hi(high*gap/(kap+2*gap)))
        r=min(R,delta+F(j+1,6)*lin)
        u=max(u,r/(1-x-(1-2*x)*r))
        v=max(v,r/(1-x+(1-2*x)*r))
    r=min(R,delta)
    u=max(u,r/(1-X-(1-2*X)*r))
    v=max(v,r/(1-X+(1-2*X)*r))
    return X0,hi(u),hi(v)


def ratio(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,fmin,sign=0):
    delta,lin,u,K=cold
    if K<k or R<=delta:return F(10**6)
    stats['calls']+=1
    Htop=sqrt(g.Utop*min(g.tup*g.ChiHi,g.chiN[1]**2/(4*g.stx)))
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


def run(*args,**kwargs):
    assert not hasattr(g,'weight_bounds')
    try:
        print('centered edge norm and signed extremes',flush=True)
        g.weight_bounds,g.weight_ratio=bounds,ratio
        return single.run(*args,**kwargs)
    finally:
        print('weight checks',stats,flush=True)
        del g.weight_bounds,g.weight_ratio


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
