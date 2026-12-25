"""No-dummy latent sampling with the lower endpoint r Z+D(1-r^2)."""
from collections import Counter
from fractions import Fraction as Q
from math import ceil
from random import Random
from review_no_dummy import exact,upper_sqrt,passes as old
from review_no_dummy_checks import q_interval


def passes(a0,z0,w,D,P,prob,root=upper_sqrt):
    a0,z0,w,D,P,prob=map(exact,(a0,z0,w,D,P,prob))
    assert __debug__ and min(a0,z0,w,D)>=0 and P>0 and 0<=prob<=1
    if not a0 or not z0 or not w:return True
    if prob<a0:return False
    z0=min(z0,a0*w)
    if z0*w<=prob*P*P:return True
    if 2*D>P:return False
    y=D/P
    R=min(1,root(a0/prob))
    M=z0/(prob*P)
    if M+y>1:return False
    for t in (1,max(1,M/R)):
        s=min(M,R*t)
        q=s+y*(1-(s/t)**2)
        u=t*t-y*s
        if q*q*(1+u)>u:return False
    return True


def audit():
    rng=Random(260258)
    stats=Counter()
    for _ in range(1000):
        n=rng.randrange(6,76)
        p=[Q(rng.randrange(1,23),100) for _ in range(n)]
        h=Q(rng.randrange(40,89),100)
        c=[h+(1-h)*Q(rng.randrange(11),10) for _ in p]
        top=Q(rng.randrange(8,28),100)
        L=[top*Q(rng.randrange(3,11),10) for _ in p]
        a=max(L)
        d=[u*v*z for u,v,z in zip(p,c,L)]
        S=sum(d)
        w=sum(u*v for u,v in zip(p,c))
        P=min(v*(1-u) for u,v in zip(p,c))
        D=max(v*u for u,v in zip(p,c))
        vals=(a*a,a*S,w,D,P)
        prob=Q(rng.randrange(20,101),100)
        if not passes(*vals,prob):
            assert not old(*vals,prob)
            continue
        if S*S<=prob*P*P:
            stats['short']+=1
            continue
        rho=a*S/prob+D*(1-a*a/prob)
        assert 0<rho<P
        assert (S*S-sum(z*z for z in d))/prob*(1/rho**2-1/P**2)>=1
        roots=[z*(S-z)/prob for z in d]
        for v,u,z,m in zip(c,p,roots,d):
            assert 0<=z<=v*u*(rho-v*u)
            assert 4*m*m<=prob*rho*rho
            if 2*v*u>rho:stats['large marginals']+=1
        lo=sum(q_interval(z/P**2)[1] for z in roots)
        hi=sum(q_interval(z/rho**2)[0] for z in roots)
        assert 2<=ceil(lo)<=hi
        stats['long']+=1
        stats['positions']+=n
        if not old(*vals,prob):stats['new']+=1
    assert min(stats['short'],stats['long'],stats['large marginals'],stats['new'])>0
    print('PASS lower amplitude arithmetic',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    audit()
