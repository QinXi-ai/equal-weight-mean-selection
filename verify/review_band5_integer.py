"""Integer-sector equal-profile polynomials. All real label masses are retained."""
from collections import Counter
from functools import lru_cache
from sys import argv
from anchor_rational import F,hi,lo,sqrt,root
from review_band7_geometry import bernstein
import review_band5_moment as pipeline

g=pipeline.g
stats=Counter()


def sector(R,S,x,z):
    if hasattr(g,'fixed_profile'):
        d,n=g.fixed_profile.pair
        assert tuple(g.fixed_profile.args)==(R,S,x,z)
        assert 64<=d<216 and R**3<=d<=S**3 and (x*n)**3<=d*d<=(z*n)**3
        return [(d,n)]
    assert 5<=R<S<=7 and F('.764')<=x<z<=F('.856')
    return [(d,n) for d in range(int(-((-R**3)//1)),int(S**3//1)+1)
                  for n in range(1,d+1) if (x*n)**3<=d*d<=(z*n)**3]


def branch(d,n):
    assert d>=27 and 2<n<d
    def one(p):
        D=d-2*p+1
        A=p*(2*n*(d-p)-D)
        Q=p*D*(4*(d-p)*n*(n-p)+p*D)
        return lo((A-sqrt(F(Q)))/(2*n*d*(p-1)))
    return max(1-F(n-1,d),max(one(i) for i in range(2,min(n,d//2)+1)))


def polynomial(d,n,b):
    # q=1-chi=T/n, c=n/d.  N(q)/D(q)=b n q (1-q)-H_eq(q)^2.
    c=F(n,d)
    eta=1-b
    u=1-b/n
    k=b*n
    return ((F(0),k,-k*(1+4*c)-n*n*eta**2,
             4*k*c*(1+c)+2*n*n*c*eta*u,-4*k*c*c-n*n*u*u*c*c),
            (F(1),-4*c,4*c*c,F(0),F(0)))


def lower(poly,l,h):
    p,q=poly
    u=bernstein(p,1-h,1-l)
    v=bernstein(q,1-h,1-l)
    assert min(v)>0
    return min(i/j for i,j in zip(u,v))


class Profile:
    def __init__(self,R,S,x,z,bins=384):
        self.targets=sector(R,S,x,z)
        assert self.targets and 2*max(F(n,d) for d,n in self.targets)<1
        self.bins=bins
        self.n0=min(n for d,n in self.targets)
        self.n1=max(n for d,n in self.targets)
        self.values={}
        self.polys=[]
        for d,n in self.targets:
            b=branch(d,n)
            assert 0<b<1
            self.polys.append(polynomial(d,n,b))
        print('integer pairs',len(self.targets),self.targets,flush=True)

    @lru_cache(16384)
    def minimum(self,l,h):
        assert 0<=l<=h<=1
        j=max(0,min(self.bins-1,int((l*self.bins)//1)))
        k=min(self.bins-1,int((h*self.bins)//1))
        for i in range(j,k+1):
            if i in self.values:continue
            left,right=F(i,self.bins),F(i+1,self.bins)
            self.values[i]=lo(min(lower(poly,left,right) for poly in self.polys))
        return min(self.values[i] for i in range(j,k+1))

    def filter(self,cells,B0,B1):
        base=g.quarter-g.defect
        n0,n1=self.n0,self.n1
        out=[]
        assert B1>0
        for p0,p1,kl,vl,ku,vu,au,cc,vc,info in cells:
            stats['rows']+=1
            tl,tr,cl,cu,j,k,ul,ub,H,G,Gp,sig,ve=info
            assert j==p0 and k==p1
            ve=max(ve,base,self.minimum(p0,p1))
            if ve>base+B1:
                stats['empty']+=1
                continue
            mid=max(p0,min(F(1,2),p1))
            cm=n0*min(p0*(1-p0),p1*(1-p1))
            cp=n1*mid*(1-mid)
            assert cp>=cm>0
            u=max(ul,lo(g.b-(base+B1)/cm))
            v=min(ub,hi(g.down_top-(base+B0)/cp))
            if u>v:continue
            h=max(H,root(cm*u))
            g0=max(G,root(u*p0/(n1*(1-p0))))
            g1=min(Gp,sqrt(v*p1/(n0*(1-p1))))
            sg=min(sig,sqrt(v*(1-p0)/(n0*p0)))
            if g0>g1:continue
            loss=1-(ve-base)/B1
            rcap=hi(loss/(1+root(1+loss*B0/(cp*v))))
            assert 0<=rcap<=F(1,2)
            assert ku>=0 and vu>=0
            au=min(au,hi(ku+vu*rcap))
            if au<kl:continue
            info=(tl,tr,cl,cu,j,k,u,v,h,g0,g1,sg,ve,rcap)
            out.append((p0,p1,kl,vl,ku,vu,au,cc,vc,info))
        return tuple(out)


def run(*args,**kwargs):
    assert not hasattr(g,'integer_profile')
    try:
        print('integer-sector Bernstein restriction',flush=True)
        profile=Profile(*map(F,args[:4]))
        g.integer_profile=profile.filter
        return pipeline.run(*args,**kwargs)
    finally:
        if hasattr(g,'integer_profile'):del g.integer_profile
        print('finite profile rows',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
