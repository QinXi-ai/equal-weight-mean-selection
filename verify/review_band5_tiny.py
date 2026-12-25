"""Use row sums for k=1 and direct edges for k=2 before k>=3 decomposition."""
from collections import Counter
from sys import argv
from anchor_rational import F,hi
import review_band5_jointgeom as pipeline

g=pipeline.g
stats=Counter()


def condition(k,L,M,uv,o,gap,P,D):
    assert k in (1,2) and min(L,M,uv,o,gap)>=0 and P>0 and D>0
    if k==1:return hi(gap/(P*D)+L*uv)
    if 2*o>=1:return F(10**6)
    v=o*uv/(2*(1-2*o))
    neg=(L+2*o*M)*uv
    pos=max(L,2*o*M)*uv+L*v
    return hi(2*max(neg,pos)/(1-2*o))


def tiny_layers(K,knots,la,high,P,Tp,t,D,Lam,f,H,uv):
    assert 0<la<high and 0<P and 0<t<F(1,2)
    if Tp<P:return False
    gap=min(g.etap-g.Gfloor,(2*g.down_top-1-g.b*g.stx/g.chiN[1]**2)*t/(1-2*t))
    if gap<0:return False
    for k in (1,2):
        left,right=max(la,k/Tp),min(high,k/P)
        if left>right:continue
        stats['tried',k]+=1
        L=Lam*max(K(l)[0] for l in (left,right,*knots) if left<=l<=right)
        val=condition(k,L,f/(D*H),uv,t/P,gap,P,D)
        if val>1:return False
        stats['passed',k]+=1
    return True


def run(*args,**kwargs):
    assert not hasattr(g,'tiny_layers')
    try:
        g.tiny_layers=tiny_layers
        print('row and direct pair layers',flush=True)
        return pipeline.run(*args,**kwargs)
    finally:
        del g.tiny_layers
        print('small layer counts',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
