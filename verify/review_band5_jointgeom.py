"""Use n*(1-b)^2 and the upper equal-profile polynomial on each chi interval."""
from collections import Counter
from functools import lru_cache
from sys import argv
from anchor_rational import F,hi,lo,root,sqrt
from review_band7_geometry import bernstein
from review_band5_integer import polynomial
import review_band5_exact as exact
import review_band5_penalty as pipeline

g=pipeline.g
stats=Counter()


@lru_cache(32768)
def amplitudes(emin,emax,U,Up,l,h):
    """Bounds on a=eta*sqrt(n*chi*(1-chi)/U)-chi with coupled n,eta."""
    assert 0<emin<=emax and 0<U<=Up and 0<l<=h<1
    low,top=emin/Up,emax/U
    amin=min(root(low*y*(1-y))-y for y in (l,h))
    if 2*l>=1 or top*(1-2*l)**2<=4*l*(1-l):
        amax=sqrt(top*l*(1-l))-l
    elif 2*h<1 and top*(1-2*h)**2>=4*h*(1-h):
        amax=sqrt(top*h*(1-h))-h
    else:amax=(sqrt(1+top)-1)/2
    assert amin<=amax
    return lo(amin),hi(amax)


def upper(poly,d,n,b,l,h):
    """b is an upper bound. Check the sign before squaring H_eq at this b."""
    if 1-b<(1-b/n)*F(n,d)*(1-l):
        mid=min(h,max(l,F(1,2)))
        return b*n*mid*(1-mid)
    p,q=poly
    u=bernstein(p,1-h,1-l)
    v=bernstein(q,1-h,1-l)
    assert min(v)>0
    return max(i/j for i,j in zip(u,v))


def rho_floor(B0,B1,H,ve_max,base):
    assert 0<=B0<=B1 and H>0
    if B0<=0 or ve_max>=base+B0:return F(0)
    f=1-max(0,ve_max-base)/B0
    return lo(f/(1+sqrt(1+f*B1/H**2)))


class Profile(exact.Profile):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        data=[(d,n,*exact.branch_range(d,n)) for d,n in self.targets]
        self.low=min((1-u)**2*n for d,n,l,u in data)
        self.high=max((1-l)**2*n for d,n,l,u in data)
        self.upoly=[(polynomial(d,n,u),d,n,u) for d,n,l,u in data]
        self.upvals={}
        print('joint integer amplitude and variance',self.low,self.high,flush=True)

    @lru_cache(16384)
    def maximum(self,l,h):
        assert 0<=l<=h<=1
        j=max(0,min(self.bins-1,int((l*self.bins)//1)))
        k=min(self.bins-1,int((h*self.bins)//1))
        for i in range(j,k+1):
            if i in self.upvals:continue
            left,right=F(i,self.bins),F(i+1,self.bins)
            self.upvals[i]=hi(max(upper(poly,d,n,t,left,right) for poly,d,n,t in self.upoly))
        return max(self.upvals[i] for i in range(j,k+1))

    def start(self,B0,B1,y0):
        if not super().start(B0,B1,y0):return False
        p0,p1=g.ChiLo,g.ChiHi
        l,h=amplitudes(self.low,self.high,g.U,g.Utop,p0,p1)
        if h<g.emin:return False
        if l>g.emin:
            stats['initial gain']+=1
            g.emin=l
            q=min(p1,max(p0,l))
            g.T=max(g.T,lo(g.U*(l+q)**2/(q*g.etap**2)))
            g.H=max(g.H,lo(g.U*(l+p0)/g.etap))
        return g.T<=g.tup

    def filter(self,cells,B0,B1):
        out=[]
        for p0,p1,kl,vl,ku,vu,au,cc,vc,info in super().filter(cells,B0,B1):
            u,v,H=info[6:9]
            l,h=amplitudes(self.low,self.high,u,v,p0,p1)
            r=rho_floor(B0,B1,H,self.maximum(p0,p1),g.quarter-g.defect)
            stats['rows']+=1
            stats['floor active']+=int(r>0)
            stats['upper gain']+=int(h<au)
            au=min(au,h)
            if r>info[13] or au<max(l,kl+r*vl):continue
            out.append((p0,p1,kl,vl,ku,vu,au,cc,vc,info+(r,l)))
        return tuple(out)


def run(*args,**kwargs):
    old=exact.Profile
    try:
        exact.Profile=Profile
        return pipeline.run(*args,**kwargs)
    finally:
        exact.Profile=old
        print('joint integer geometry counts',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
