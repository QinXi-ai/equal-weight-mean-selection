"""Rebuild raw edge arrays, singleton row sums and direct pair probabilities."""
from collections import Counter
from random import Random
from anchor_rational import F
from review_band5_tiny import condition


def verify():
    rng=Random(78174)
    stats=Counter()
    for _ in range(220):
        n=rng.randrange(8,27)
        b=F(rng.randrange(766,827),1000)
        eta=1-b
        beta=b/rng.randrange(30,46)
        kap=2*b-1-beta
        tags=[F(rng.randrange(7,24),100) for i in range(n)]
        T=sum(tags)
        gram=[eta-kap*t/(1-2*t) for t in tags]
        x=[t/T for t in tags]
        G=sum(u*v for u,v in zip(x,gram))
        D=1-beta-2*G
        Dp=D-(eta-G)/T
        assert Dp>0
        H=F(rng.randrange(157,224),100)
        f=F(rng.randrange(35,127),100)
        M=f/(D*H)
        v=[H*(G-y)/f for y in gram]
        o=max(x)
        uv=max(map(abs,v))
        bar=sum(q*z/(1-2*q) for q,z in zip(x,v))/(1+sum(q/(1-2*q) for q in x))
        assert 0<=bar<=o*uv/(2*(1-2*o))
        Z=[(z-bar)/(1-2*q) for q,z in zip(x,v)]
        L=F(rng.randrange(50,181),100)
        for sign in (-1,1):
            w=[sign*L*z+M*(y-z) for y,z in zip(v,Z)]
            edge=[(i,j,D*tags[i]*tags[j]*(1+w[i]+w[j])) for i in range(n) for j in range(i)]
            s=2*sum(y for i,j,y in edge)
            assert s==T*T*Dp
            rows=[sum(y for i,j,y in edge if i==l or j==l) for l in range(n)]
            gap=eta-min(gram)
            val1=condition(1,L,M,uv,o,gap,T,D)
            val2=condition(2,L,M,uv,o,gap,T,D)
            for i,row in enumerate(rows):
                expected=1-(eta-gram[i])/(D*T)+sign*L*v[i]
                assert row==tags[i]*D*T*expected and expected>=1-val1
                assert 2*w[i]>=-val2
                stats['rows']+=1
            assert sum(rows)==s
            if val1<=1:
                assert min(rows)>=0 and sum(r/s for r in rows)==1
                stats['singleton']+=1
            if val2<=1:
                assert min(z for i,j,z in edge)>=0
                assert sum(2*z/s for i,j,z in edge)==1
                assert sum(2*r/s for r in rows)==2
                stats['pair']+=1
            stats['edges']+=len(edge)
    assert stats['singleton']>100 and stats['pair']>50
    print('PASS singleton rows, pair weights and conditional moments',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
