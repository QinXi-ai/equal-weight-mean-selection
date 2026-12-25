"""Use exact adjacent-branch ranges before the first geometry pass."""
from sys import argv
from collections import Counter
from anchor_rational import F,hi,lo,root,sqrt
import review_band5_direction as direction
import review_band5_integer as integer
import review_band5_clique as pipeline

g=pipeline.g
stats=Counter()
raw_regression=direction.regression


def regression(m,c,e,G,GL,lower):
    u=min(F(1),g.Utop/g.b)
    assert u>0
    return raw_regression(m*u,c*u,e*u,G,GL,lower)


def branch_range(d,n):
    b=integer.branch(d,n)
    top=min(F(1),hi(b+F(1,10**8)))
    assert top>=max(F(n,2*n-1),1-F(n-1,d))
    for h in range(2,min(n,d//2)+1):
        D=d-2*h+1
        A=h*(2*n*(d-h)-D)
        rad=h*D*(4*(d-h)*n*(n-h)+h*D)
        gap=max(F(0),A-2*n*d*(h-1)*top)
        assert gap*gap<=rad
    return b,top


class Profile(integer.Profile):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        data=[(*branch_range(d,n),n) for d,n in self.targets]
        self.b=min(b for b,t,n in data)
        self.top=max(t for b,t,n in data)
        self.beta=hi(max(t/n for b,t,n in data))
        self.kap=lo(min(2*b-1-t/n for b,t,n in data))
        assert 0<self.b<=self.top<1 and self.kap>0
        print('integer adjacent bounds',self.b,self.top,self.beta,self.kap,flush=True)
        g.integer_start=self.start

    def start(self,B0,B1,y0):
        stats['calls']+=1
        g.b=max(g.b,self.b)
        g.down_top=min(g.down_top,self.top)
        g.etap=1-g.b
        g.beta=min(g.beta,self.beta)
        g.kap=max(g.kap,self.kap)
        assert g.b<=g.down_top and g.etap>0 and g.kap>0
        n0,n1=self.n0,self.n1
        p0,p1=g.ChiLo,g.ChiHi
        base=g.quarter-g.defect
        if self.minimum(p0,p1)>base+B1:
            stats['infeasible']+=1
            return False
        m=min(p1,max(p0,g.half))
        cl=max(g.C,n0*min(p0*(1-p0),p1*(1-p1)))
        cu=n1*m*(1-m)
        if cl>cu:return False
        g.U=max(g.U,lo(g.b-(base+B1)/cl))
        g.Utop=min(g.Utop,hi(g.down_top-(base+B0)/cu))
        if g.U>g.Utop:return False
        g.C=cl
        g.H=max(g.H,root(cl*g.U))
        g.Gmin=max(g.Gmin,root(g.U*p0/(n1*(1-p0))))
        g.Gplus=min(g.Gplus,sqrt(g.Utop*p1/(n0*(1-p1))))
        g.sig=min(g.sig,sqrt(g.Utop*(1-p0)/(n0*p0)))
        a=max(g.emin,2*y0/g.Scap-1,(1-g.down_top)*root(cl/g.Utop)-p1)
        g.emin=lo(a)
        q=min(p1,max(p0,a))
        g.T=max(g.T,n0*(1-p1),lo(g.U*(a+q)**2/(q*g.etap**2)))
        g.tup=min(g.tup,n1*(1-p0))
        g.H=max(g.H,lo(g.U*(a+p0)/g.etap))
        return g.T<=g.tup and g.Gmin<=g.Gplus and g.H**2<=cu*g.Utop


def run(*args,**kwargs):
    old=integer.Profile,direction.regression
    assert not hasattr(g,'integer_start')
    try:
        integer.Profile,direction.regression=Profile,regression
        print('integer initial conditions and U/b regression',flush=True)
        return pipeline.run(*args,**kwargs)
    finally:
        integer.Profile,direction.regression=old
        if hasattr(g,'integer_start'):del g.integer_start
        print('initial profile counts',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
