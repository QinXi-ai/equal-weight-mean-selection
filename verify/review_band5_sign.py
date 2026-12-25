"""Sign-restricted amplitudes and sharper positive edge energy."""
from collections import Counter
from sys import argv
from anchor_rational import F,hi,sqrt
import review_band5_weight as weight
import review_band5_direction as pipeline

g=pipeline.g
stats=Counter()


def negative(la,high,p,d,q,f,H,core,Lam,Wminus):
    scale=min(Lam,max(core,f*max(0,Wminus-1)/(H*q)))
    def pair(l):
        a=scale*min(l/p,1+(l-p+3*d)/(4*p))
        return a/l,a*a/l
    candidates=[pair(l) for l in (la,high,min(high,max(la,p+d)))]
    return hi(max(t[0] for t in candidates)),sqrt(max(t[1] for t in candidates))


def positive(L,L2,M,f,high,P,o,z,ratio,y0,R,E,m0,lower):
    u=hi(g.cut*(1-g.fall*y0)*sqrt(max(F(1),ratio)))
    if hasattr(g,'vertex_limit'):u=g.vertex_limit(u)
    v=hi(g.Utop*z*ratio/P)
    gap=1-2*o
    bar=hi(min(o*sqrt(v)/(2*gap),v*f/(P*g.H*g.kap*gap**2)))
    den=gap*(1-2*M*bar)
    if den<=0:return R,E,None
    delta=hi((max(0,2*o*M-lower)*u+2*L*bar)/den)
    lin=hi(L*u/den)
    R=min(R,hi((max(L,2*o*M)*u+2*max(L,M)*bar)/den))
    K=F((high*(g.tup-g.U*m0))//1)
    if K<2:return R,E,None
    E=min(E,hi((max(L2,2*o*M*sqrt(high))/den)**2*g.Utop*z*ratio*(1-1/K)))
    return R,E,(delta,lin,u,K)


def sign_ratio(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,fmin,L,L2,M,f,o,ratio,
               varying,d,p,q,core,Lam,Wminus):
    stats['calls']+=1
    # A=a_X+t(k-P_X) >= q-d/p, and Lambda_X>=1.
    r,e,c=positive(L,L2,M,f,high,P,o,z,ratio,y0,R,E,m0,max(0,q-d/p)/high)
    if not c:return F(10**6)
    first=weight.ratio(la,high,k,r,e,X,m0,P,GL,G,z,B1,y0,c,fmin,sign=1)
    if first>1:return first
    stats['positive']+=1
    if varying:
        m,n=negative(la,high,p,d,q,f,g.H,core,Lam,Wminus)
        L,L2=min(L,m),min(L2,n)
        R,E,cold=weight.bounds(L,L2,M,f,high,P,o,z,ratio,y0,R,E,m0)
        if not cold:return F(10**6)
    last=weight.ratio(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,fmin,sign=-1)
    if last<=1:stats['passed']+=1
    return max(first,last)


def run(*args,**kwargs):
    assert not hasattr(g,'sign_ratio')
    try:
        print('sign restricted amplitude and positive edge energy',flush=True)
        g.sign_ratio=sign_ratio
        return pipeline.run(*args,**kwargs)
    finally:
        del g.sign_ratio
        print('sign checks',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
