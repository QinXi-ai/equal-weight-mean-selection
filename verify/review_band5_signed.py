"""Use the signed displacement in the reciprocal moment and in the two regressors."""
from collections import Counter
from sys import argv
from anchor_rational import F,lo,hi,root,sqrt
import review_band5_axis as runner
import review_band6_edge as edge
import review_axis_latent as latent

g=runner.g
counts=Counter()


def moments(T,Tp,U,Up,H,Hp,G,Gp,m0,m,yB,l,h,ell,top):
    """Bounds on absolute weighted g sum, weighted square, and two axis masses."""
    p=T/Up-m
    pp=Tp/U-m0
    assert p>0 and pp>=p and H>0 and Hp>=H and yB>=0 and 0<=G<=Gp
    low=(p/Hp if l>=0 else pp/H)*l
    high=(pp/H if h>=0 else p/Hp)*h
    gsum=m*Gp-low
    c=max(gsum,high-m0*G)
    # C2 = mu G^2 - 2 G (T/U-mu) s/H + (yB-(T/U-mu)s^2)/H^2.
    sq=max(F(0),l,-h)**2
    e=m*Gp**2-2*(G if low>=0 else Gp)*low+max(0,yB-p*sq)/H**2
    d=top-ell
    assert d>0
    zmax=(m*max(0,Gp-ell)-low)/d
    zmin=(m0*max(0,G-ell)-high)/d
    # Use G >= ell even if only the weaker explicit G lower bound is available.
    return hi(max(0,c)),hi(max(0,e)),lo(max(0,zmin)),hi(min(m,max(0,zmax)))


def shift_bound(T,Tp,U,Up,m0,m,c,C,yB,YB,B0,z,neg,A,K,Q,l,h):
    """A single signed interval [l,h]. c <= actual cut <= C, K >= A+Y_i/U."""
    w=T/Up
    W=Tp/U
    L=(w if l>=0 else W)*l
    R=(W if h>=0 else w)*h
    J=max(m0*c*c,yB+w*max(F(0),l,-h)**2)
    Jp=YB+W*max(l*l,h*h)
    if J>Jp or m*Jp<max(0,L,-R)**2:return None
    if c:
        neg=min(neg,hi((sqrt(m*Jp)-L)/(2*c)))
        if neg<0:return None
    d0=max(F(0),A-h/(U if h>=0 else Up))
    d1=min(K,A-l/(Up if l>=0 else U))
    if d0>d1 or d1<=0:return None
    # T q <= Q. The upper bound Q+T(s-Q/T)^2/(AU-Q/T) increases in Q.
    den=T*U*A-Q
    if den<=0:return neg,z
    rhs=Q+max(((T if l>=0 else Tp)*l-Q)**2,((Tp if h>=0 else T)*h-Q)**2)/den
    cost=J/K
    if c>0 and d0*U>c:
        def v(d):return d*(1-d/K)
        extra=m0*min(v(d0),v(d1))+J/(Up*Up*K)-R/(U if R>=0 else Up)
        if extra>0:
            cost+=c*c*extra/(d1*d1-(c/Up)**2)
    if cost>rhs:return None
    if 'signed_endpoint' in globals():
        C=signed_endpoint(T,Tp,U,Up,A,K,Q,cost,l,h,C)
        if C is None:return None
    if B0:
        upper=hi((rhs-cost)*min(K,d1+C/U)/B0)
        if 'residual_cost' in globals():
            upper=min(upper,residual_cost(rhs-cost,Tp-m0*U,d1,C,U,K,B0))
        z=min(z,upper)
    return neg,z


class Post:
    def __init__(self,n,original):
        self.n=n
        self.original=original
        self.rows=[]
        self.bounds=None

    def after(self,B0,B1,y0,y1,m0,m,res):
        self.bounds=None
        self.rows=[]
        z,t,sh,neg,omega,op=res
        if m<=0 or B0<=0 or y0<=0 or not g.feed or B1-B0>B1/4:return res
        T,Tp,U,Up,H,G,Gp=g.newT,g.tup,g.U,g.Utop,g.H,g.Gmin,g.newG
        Hp=sqrt(Up*min(Tp*g.ChiHi,g.chiN[1]**2/(4*g.stx)))
        if T>Tp or Hp<H or Gp<G or U>Up:return None
        assert T>m*Up and 0<G and 0<=m0<=m
        c=lo(g.cut*(1-g.fall*y1)*root(max(B0,g.f0**2)))
        C=hi(g.cut*(1-g.fall*y0)*sqrt(max(B1,g.f0**2)))
        A=max(row[-1] for row in g.feed)
        a0=max(g.emin,g.nexar,min(row[-2] for row in g.feed))
        if A<a0:return None
        K=hi(A+g.Scap-(1-g.Scap)*a0)
        D=min(B1,B1+g.quarter-g.defect-min(row[12] for row in g.feed))
        if D<=0:return None
        Q=hi(D/(1+root(1+D/Hp**2)))
        assert c>0 and C>=c and K>0 and A>0
        bound=hi(Up*sqrt(m*y1*B1/(T*(T-Up*m))))
        self.args=(T,Tp,U,Up,H,Hp,G,Gp,m0,m,y1*B1)
        counts['considered']+=1
        for i in range(self.n):
            l,h=((2*i-self.n)*bound/self.n,(2*i+2-self.n)*bound/self.n)
            pair=shift_bound(T,Tp,U,Up,m0,m,c,C,y0*B0,y1*B1,B0,z,neg,A,K,Q,l,h)
            if pair is not None:self.rows.append((l,h,*pair))
        if not self.rows:
            counts['excluded']+=1
            return None
        row=self.reduce(F(0),neg,z)
        if row is None:return None
        n1,z1=row
        if n1<neg:counts['negative']+=1
        if z1<z:counts['residual']+=1
        return z1,t,sh,n1,omega,op

    def reduce(self,n0,n1,z):
        self.bounds=None
        if not self.rows:return n1,z
        rows=[p for p in self.rows if p[2]>=n0]
        if not rows:return None
        l=min(p[0] for p in rows)
        h=max(p[1] for p in rows)
        if g.g>g.Gfloor:
            self.bounds=moments(*self.args,l,h,g.Gfloor,g.g)
        return min(n1,max(p[2] for p in rows)),min(z,max(p[3] for p in rows))

    def costs(self,*args):
        c,e=self.original[0](*args)
        if self.bounds:
            c1,e1,_,_=self.bounds
            c,e=min(c,c1),min(e,e1)
        return c,e

    def direct(self,*args,**kwargs):
        if self.bounds:
            _,_,l,h=self.bounds
            kwargs['zlow']=max(l,kwargs.get('zlow') or F(0))
            kwargs['zhigh']=min(h,kwargs.get('zhigh',h))
        return self.original[1](*args,**kwargs)


def run(*args,n=12,maxsplit=4,diagnostic=False,r6=False):
    assert not hasattr(g,'signed_post') and n>=2
    old=latent.costs,latent.direct
    p=Post(n,old)
    try:
        g.signed_post,g.signed_range=p.after,p.reduce
        latent.costs,latent.direct=p.costs,p.direct
        return (edge.run if r6 else runner.run)(*args,maxsplit=maxsplit,diagnostic=diagnostic)
    finally:
        print('signed checks',counts,flush=True)
        del g.signed_post,g.signed_range
        latent.costs,latent.direct=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[2:],maxsplit=int(argv[1])):raise SystemExit(1)
