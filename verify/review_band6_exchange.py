"""Refine the maximum ordinary label inside a fixed residual (B,y,m) box."""
from functools import lru_cache
from sys import argv
from anchor_rational import F,lo,hi,root,sqrt
import review_band6_axis as runner


@lru_cache(12000)
def exchange(B1,R,end,x,z,T,tup,tmin,C,U,H,chi0,chi1,sig,emin,
             b,bmax,kap,beta,eta0,eta1,Gfloor,Scap,Tmax):
    assert ((6<=R<=end<=7 and F('.764')<=x<=z<=F('.819')) or
            (5<=R<=end<=6 and F('.787')<=x<=z<=F('.856')) or
            (4<=R<=end<=5 and F('.78')<=x<=z<=F('.94')))
    n0,n1=R**2/z,end**2/x
    A0,A1=n0*chi0,n1*chi1
    if A0<=1 or Tmax<=tmin:return Gfloor,Scap,Tmax
    kmax=2*bmax-1-b/n1
    assert 0<kap<=kmax<1 and H>1 and B1>0
    # Upper average squared deviation of all d (zero-padded) small labels.
    var=hi(B1*(1-2*tmin)**2/(2*kap*H*R**3))
    s0=max(0,1/(end*z)-1/R**3)
    s1=1/(R*x)-1/end**3
    sig0=max(H/A1,root(U*T/chi1)/n1)
    if sig0>sig:return Gfloor,Scap,Tmax
    D0=max(eta0+sig0,(1+emin)*root(4*x*U)/end)
    D1=eta1+sig
    if D0>D1:return Gfloor,Scap,Tmax
    assert 0<D0<=D1 and eta0>0
    # Necessary exchange must hold at a real x_* in [l,c].
    def test(l,c):
        l=max(l,tmin)
        if l>c:return F(1),F(0),F(0)
        v=1-s0*(1-2*c)-2*tmin
        extra=F(0)
        if v>0 and s1<1:
            def value(y):
                return 2*tmin-(tmin**2+var)/y-s1*y
            extra=2*(1-c)*kap*max(0,min(value(l),value(c)))/v
        den=2*b*(1-1/(A0+l))-kmax*c+extra
        rad=max(0,1-4*b*l/(1+l/A0))*max(0,1-l/tup)/(1+l/A1)
        coeff=sqrt(bmax*rad/U)
        high=eta1+sig*coeff
        q=coeff-1
        frac=1+max(q*sig0/(eta1+sig0),q*sig/(eta0+sig))
        return den,high,frac
    cap=Tmax
    ratio=min(cap/D0,Scap/kap)
    for _ in range(2):
        l,h=F(0),cap
        for _ in range(8):
            m=(l+h)/2
            den,bound,_=test(m,cap)
            if m*den>bound:h=m
            else:l=m
        cap=min(cap,hi(h))
        l,h=F(0),min(ratio,cap/D0)
        for _ in range(9):
            m=(l+h)/2
            den,_,bound=test(D0*m,cap)
            if m*den>bound:h=m
            else:l=m
        ratio=min(ratio,hi(h))
        cap=min(cap,hi(D1*ratio))
    if cap<tmin:
        # A contradiction could be used to exclude the box. Stay conservative.
        return Gfloor,Scap,Tmax
    S=min(Scap,hi(kmax*ratio/(1-2*cap)))
    floor=max(Gfloor,lo((1-S)*eta0-S*sig),
              lo(eta0-kmax*cap/(1-2*cap)))
    if floor>eta1:return Gfloor,Scap,Tmax
    return floor,S,cap


def refine(g,B1):
    g.Gfloor,g.Scap,g.Tmax=exchange(B1,*g.chiN,g.stx,g.stz,g.T,g.tup,g.tmin,g.C,g.U,
             g.H,g.ChiLo,g.ChiHi,g.sig,g.emin,g.b,g.down_top,g.kap,g.beta,1-g.down_top,
             g.etap,g.Gfloor,g.Scap,g.Tmax)


def run(*args):
    g=runner.g
    backup=g.bound_cost
    def cost(B0,B1,y0,y1,m0,m1,P):
        refine(g,B1)
        return backup(B0,B1,y0,y1,m0,m1,P)
    try:
        g.bound_cost=cost
        ans=runner.run(*args)
        print('exchange cache',exchange.cache_info(),flush=True)
        return ans
    finally:
        g.bound_cost=backup


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
