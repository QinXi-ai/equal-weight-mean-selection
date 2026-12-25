"""Use a small-count product-difference clique when the positive tail is short."""
from collections import Counter
from sys import argv
from anchor_rational import F,lo,hi,root,sqrt
import review_band5_integer as pipeline
import review_band5_sign as signed

g=pipeline.g
stats=Counter()
baseline=signed.sign_ratio


def positive_cap(gap,kap,scale,energy,u):
    """If v_i>0, t_i >= (gap+scale*v_i)_+ / (kap+2*(gap+scale*v_i)_+)."""
    assert kap>0 and energy>=0 and min(scale,u)>0
    def over(t):
        w=max(0,gap+scale*t)
        return t*t*w>energy*(kap+2*w)
    if not over(u):return u
    a,b=F(0),u
    for _ in range(8):
        m=(a+b)/2
        if over(m):b=m
        else:a=m
    return hi(b)


def theorem(o,u,v,K):
    """Exact rational choice of the Lorentz center, with an outward sufficient test."""
    assert 0<o and 0<=u<F(1,2) and 0<=v<F(1,2) and K>=3
    a=1-2*u
    b=1+2*v
    c=root(a*b)
    if not a<=c<=b:c=a
    M=F(((1+c)/(o*(b+c)))//1-1)
    if 2*M<3*K+1:return F(10**6),M,c
    r=max((c-a)/(c+a),(b-c)/(b+c))
    return hi(r*r*(K*M-K-1)/(M-K-1)),M,c


def clique(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,fmin,L,L2,M,f,o,ratio,
           varying,d,p,q,core,Lam,Wminus):
    ans=baseline(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,fmin,L,L2,M,f,o,ratio,
                 varying,d,p,q,core,Lam,Wminus)
    if ans<=1:return ans
    delta,lin,u,K=cold
    if K<k or K>28 or K<3 or R<=delta:return ans
    stats['considered']+=1
    # The symmetric test is independent of the signs and requires no energy.
    plain=theorem(o,R,R,K)[0]
    if plain<=1:
        stats['plain']+=1
        return plain
    scale=fmin/sqrt(g.Utop*min(g.tup*g.ChiHi,g.chiN[1]**2/(4*g.stx)))
    kapmax=2*g.down_top-1-g.b*g.stx/g.chiN[1]**2
    pos=positive_cap(1-g.down_top-G,kapmax,scale,g.Utop*z*ratio,u)
    top=min(R,hi(delta+lin*pos/u))
    if top==R:return ans
    bound=max(theorem(o,R,top,K)[0],theorem(o,top,R,K)[0])
    if bound<=1:stats['signed']+=1
    return min(ans,bound)


def run(*args,**kwargs):
    assert signed.sign_ratio is baseline
    try:
        print('small-count clique and signed coordinate cap',flush=True)
        signed.sign_ratio=clique
        return pipeline.run(*args,**kwargs)
    finally:
        signed.sign_ratio=baseline
        print('small-count clique checks',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
