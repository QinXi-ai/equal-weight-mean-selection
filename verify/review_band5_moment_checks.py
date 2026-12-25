"""Check the rational sharp residual bound directly on centered profiles."""
from random import Random
from collections import Counter
from anchor_rational import F
from review_band5_moment import residual_cost,signed
from review_band5_signed_checks import verify as verify_profiles


def verify():
    rng=Random(618084)
    stats=Counter()
    for trial in range(1050):
        n=2 if trial%3==0 else rng.randrange(3,35)
        weights=[F(rng.randrange(1,101),100) for _ in range(n)]
        x=[F(rng.randrange(1,100),100) for _ in range(n)]
        w=sum(weights)
        mean=sum(a*b for a,b in zip(weights,x))/w
        Z=[t-mean for t in x]
        U=F(rng.randrange(45,91),100)
        D=-min(Z)/U+F(rng.randrange(2,50),100)
        C=max(Z)
        if C<=0:continue
        B=F(rng.randrange(5,180),100)
        v=sum(a*b*b for a,b in zip(weights,Z))
        L=sum(a*b*b/(D+b/U) for a,b in zip(weights,Z))
        K=D+C/U
        T0=w*U
        assert T0*D*C>v
        exact=L*K*T0*D*C/(T0*D*C+L*K)
        assert v<=exact<L*K
        if n==2:
            assert exact==v
            stats['sharp']+=1
        for h in (F(1),F('1.05')):
            val=residual_cost(L*h,T0*h,D*h,C*h,U/h,K*h,B/h)
            assert val*B>=v
            stats['intervals']+=1
        stats['coordinates']+=n
    assert stats['sharp']>300
    try:
        signed.residual_cost=residual_cost
        verify_profiles()
    finally:del signed.residual_cost
    print('PASS sharp residual reciprocal moment and full shift',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
