"""Individual residual-coordinate bounds from the reciprocal identity at the true a."""
from sys import argv
from collections import Counter
from anchor_rational import F,hi,root,sqrt
import review_band5_signed as signed
import review_band5_signed2 as layer
import review_band5_penalty as pipeline

g=pipeline.g
stats=Counter()
raw_loss=pipeline.penalty


def endpoint(T,Tp,U,Up,a,A,H,kap,Q,cost,l,h,C):
    """True reciprocal budget and the positive endpoint of Z^2 <= L (K+2Z)."""
    assert 0<T<=Tp and 0<U<=Up and 0<a<=A and H>0 and kap>0
    assert l<=h and min(Q,cost,C)>=0
    den=T*U*a-Q
    if den<=0:return C
    J=H*kap+2*(Up*A-l)
    if J<=0:return None
    low=(T if l>=0 else Tp)*l
    high=(Tp if h>=0 else T)*h
    L=Q+max((low-Q)**2,(high-Q)**2)/den-cost
    if L<0:return None
    return min(C,max(F(1,10**10),hi(L+sqrt(L*(L+J)))))


class Post(layer.Post):
    def __init__(self,*args):
        super().__init__(*args)
        signed.signed_endpoint=self.endpoint
        g.vertex_limit=self.vertex_limit

    def after(self,*args):
        self.const=None
        self.fmax=None
        self.coord={}
        return super().after(*args)

    def endpoint(self,T,Tp,U,Up,A,K,Q,cost,l,h,C):
        if self.const is None:
            a=max(g.emin,g.nexar,min(row[-2] for row in g.feed))
            H=self.args[5]
            kap=2*g.down_top-1-g.b*g.stx/g.chiN[1]**2
            self.const=a,A,H,kap
        upper=endpoint(T,Tp,U,Up,*self.const,Q,cost,l,h,C)
        stats['pieces']+=1
        if upper is not None:
            self.coord[l,h]=upper
            stats['improved']+=int(upper<C)
        return upper

    def reduce(self,n0,n1,z):
        self.fmax=None
        result=super().reduce(n0,n1,z)
        if result is not None and self.rows:
            self.fmax=max(self.coord[l,h] for l,h,neg,_,a in self.rows
                          if neg>=n0 and a<=min(n1,neg))
        return result

    def vertex_limit(self,val):
        return val if self.fmax is None else min(val,self.fmax/self.fmin)


def penalty(B0,B1,y0,y1,m,db,sh):
    d=raw_loss(B0,B1,y0,y1,m,db,sh)
    post=g.vertex_limit.__self__
    post.fmin=root(max(g.f0**2,(B0*(1-y1)-g.defect-d/4)/(1+d)))
    assert post.fmin>0
    return d


def run(*args,**kwargs):
    assert not hasattr(g,'vertex_limit') and not hasattr(signed,'signed_endpoint')
    old=layer.Post,pipeline.penalty
    try:
        layer.Post,pipeline.penalty=Post,penalty
        print('actual denominator coordinate bound',flush=True)
        return pipeline.run(*args,**kwargs)
    finally:
        layer.Post,pipeline.penalty=old
        if hasattr(g,'vertex_limit'):del g.vertex_limit
        if hasattr(signed,'signed_endpoint'):del signed.signed_endpoint
        print('coordinate bound counts',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
