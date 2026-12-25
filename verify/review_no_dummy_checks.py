"""Check the latent no-dummy test from squared raw column data."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import isqrt,ceil
from random import Random
from review_no_dummy import probability,passes


def q_interval(x):
    v=1-4*x
    assert 0<=v<=1
    n=10**15
    y=isqrt((n*n*v)//1)
    assert y*y<=n*n*v<(y+1)**2
    return (1-F(y+1,n))/2,(1-F(y,n))/2


def audit_column(p,c,L,stats):
    a=max(L)
    d=[u*v*z for u,v,z in zip(p,c,L)]
    S=sum(d)
    m=sum(u*v for u,v in zip(p,c))
    P=min(v*(1-u) for u,v in zip(p,c))
    D=max(v*u for u,v in zip(p,c))
    values=(a*a,a*S,m,D,P)
    prob=probability(*values)
    if prob is None:
        stats['outside sufficient region']+=1
        return
    assert passes(*values,prob) and prob>=a*a
    if not passes(*values,prob,sharp=False):
        stats['negative term used']+=1
    if S*S<=prob*P*P:
        stats['short']+=1
        return
    rho=max(2*D,a*S/prob+D*(1-a*a/prob))
    assert 0<rho<P
    lower=(S*S-sum(z*z for z in d))/prob*(1/rho**2-1/P**2)
    assert lower>=1
    vals=[z*(S-z)/prob for z in d]
    for u,v,z in zip(p,c,vals):
        assert 0<=z<=v*u*(rho-v*u)
    low=sum(q_interval(z/P**2)[1] for z in vals)
    high=sum(q_interval(z/rho**2)[0] for z in vals)
    k=ceil(low)
    assert 2<=k<=high
    stats['long']+=1
    stats['long positions']+=len(p)
    if k>=5:stats['k >= 5']+=1


def explicit(stats):
    # q=1/5, A=4/3, all ten u_i=2/15, Y a uniform two-subset.
    for j in range(61,71):
        rho=F(j,100)
        n=10
        p=F(1,5)
        v=F(2,15)*rho
        col=v/p
        assert passes(col**2,n*v*col,n*p,p,1-p,F(1))
        states=[]
        for pair in combinations(range(n),2):
            z=[p+rho*(int(i in pair)-F(1,5)) for i in range(n)]
            assert max(z)<=1 and min(z)>=0 and sum(z)==n*p
            states.append(z)
        for i in range(n):
            assert sum(x[i] for x in states)==len(states)*p
            for k in range(i):
                assert sum(x[i]*x[k] for x in states)==len(states)*(p*p-v*v)
                stats['explicit cross moments']+=1
        stats['explicit states']+=len(states)


def verify():
    rng=Random(871021)
    stats=Counter()
    explicit(stats)
    for _ in range(300):
        n=rng.randrange(7,111)
        p=[F(rng.randrange(2,18),100) for _ in range(n)]
        h=F(rng.randrange(4,11),10)
        c=[h+(1-h)*F(rng.randrange(11),10) for _ in p]
        top=F(rng.randrange(8,30),100)
        L=[top*F(rng.randrange(3,11),10) for _ in p]
        audit_column(p,c,L,stats)
    assert stats['long'] and stats['short'] and stats['negative term used']
    print('PASS no-dummy arithmetic',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
