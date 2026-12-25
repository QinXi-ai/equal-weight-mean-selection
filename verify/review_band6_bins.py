"""Use joint bounds on c_i p_i and the normalized latent column at the same i."""
from functools import lru_cache
from sys import argv
from anchor_rational import F,lo,hi,root,sqrt
import review_axis_latent as latent
import review_band6_exchange as local
import review_band6_axis as runner
import review_no_dummy_strong as strong

g=runner.g


@lru_cache(16384)
def envelopes(ell,e,top,b,beta0,beta,kap,tmax,h,D,bins=8):
    assert 0<e<=top and ell<e and beta0+top*ell>=0 and b==1-e
    groups=[[] for _ in range(4)]
    for j in range(bins):
        l=ell+(e-ell)*j/bins
        u=ell+(e-ell)*(j+1)/bins
        t=min(tmax,(e-l)/(kap+2*(e-l)))
        cj=h+(1-h)*(u-ell)/(top-ell)
        bound=min(D,hi(t*(1-l)*cj))
        aa=b*(beta+top*u)/((1-u)*(beta+top**2))
        bb=(1-ell)*(top-l)/((1-l)*(top-ell))
        if ell<0:
            cc=b*(u-ell)/((1-u)*(e-ell))
            dd=F(1)
        else:
            cc=b*u/((1-u)*e)
            dd=b/(1-u)
        for points,ratio in zip(groups,(aa,bb,cc,dd)):
            ratio=min(F(1),hi(ratio))
            assert 0<=ratio<=1 and 0<bound<=D
            points.append((ratio,bound))
    min_a=lo((beta0+top*ell)/((1-ell)*sqrt(beta+top**2)))
    min_b=F(0)
    if ell<0:
        min_c=F(0)
        min_d=lo(min((beta0+ell**2)/(1-ell),(beta0+ell*e)/b)/sqrt(beta+ell**2))
    else:
        min_c=lo(ell/(1-ell))
        min_d=lo(root(beta0)/(1-ell))
    out=[]
    for points,Lmin in zip(groups,(min_a,min_b,min_c,min_d)):
        assert Lmin>=0
        front=[]
        value=F(0)
        for ratio,v in sorted(points,reverse=True):
            if v>value:
                front.append((ratio,v))
                value=v
        out.append((tuple(front),Lmin,max(r*d for r,d in front),max(d for r,d in front)))
    return tuple(out)


def passes(a0,z0,w,h,pmax,prob,env):
    if not a0 or not z0 or not w:return True
    if prob<a0:return False
    front,Lmin,product,D=env
    assert 0<a0<=prob<=1 and 0<h<=1 and 0<pmax<1
    P=h*(1-pmax*(1-min(1,Lmin/sqrt(prob))))
    z0=min(z0,a0*w)
    if z0*w<=prob*P*P:return True
    if 2*D>P:return False
    R=min(1,sqrt(a0/prob))
    M=z0/(prob*P)
    if any(k*M+d/P>1 for k,d in front):return False
    for t in (F(1),max(F(1),M/R)):
        s=min(M,R*t)
        u=t*t-product*s/P
        for k,d in front:
            q=k*s+d/P*(1-(k*s/t)**2)
            if q*q*(1+u)>u:return False
    return True


def admit(pair,env,w,h,pmax):
    a,z,b,v=pair
    A,B=env
    if a+b>1:return False
    if not z+v:return True
    def yes(p):
        return passes(a,z,w,h,pmax,p,A) and passes(b,v,w,h,pmax,1-p,B)
    for p in (max(a,min(1-b,z/(z+v))),a+(1-a-b)*z/(z+v)):
        if yes(p):return True
    left,right=a,1-b
    for _ in range(7):
        q=(left+right)/2
        if passes(a,z,w,h,pmax,q,A):
            if passes(b,v,w,h,pmax,1-q,B):return True
            right=q
        else:left=q
    return False


def selector(alt,orig,w,D,P,h,pmax):
    if latent.mix(*alt,w,D,P) or latent.mix(*orig,w,D,P):return True
    if g.Gfloor>=g.etap:return False
    beta0=g.b*g.stx/g.chiN[1]**2
    env=envelopes(g.Gfloor,g.etap,g.g,g.b,beta0,g.beta,g.kap,g.Tmax,h,D)
    return admit(alt,env[2:],w,h,pmax) or admit(orig,env[:2],w,h,pmax)


def direct(*args,**kwargs):
    return latent.direct(*args,**kwargs,selector=selector)


def run(*args):
    old=latent.passes,runner.axis.direct,runner.mix.direct
    try:
        latent.passes,runner.axis.direct,runner.mix.direct=strong.passes,direct,direct
        ans=local.run(*args)
        print('envelope cache',envelopes.cache_info(),flush=True)
        return ans
    finally:
        latent.passes,runner.axis.direct,runner.mix.direct=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
