"""Test the actual interval budget against independent rational profiles.

The profiles enforce the aggregate inequality (94) and 0 <= u_i <= a_i.
All inequalities for the true profiles below use Python Fraction.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from universal_geom_rotate import Jensen,F


def audit(d,n,counts):
    z=Jensen(d,n)
    k=Q(int(z.k.numerator),int(z.k.denominator))
    for r,mode,target in product(range(1,9),range(5),[Q(1),Q(2,3)]):
        center=Q(2*n,3*d)
        v=[center]*(d-8)
        v += [center+Q((2*j-7)*r,480) for j in range(8)]
        if r%2==0:v[0]=Q(0)
        if r%3==0:v[1]=Q(1,1000)
        T=sum(v)
        t=T/d
        assert 0<=min(v)<max(v)<Q(1,2)
        loss=k*sum((x-t)**2/(1-2*x) for x in v)/(1-2*t)**2
        L,U,W=T-Q(r,500),T+Q(r,700),loss+Q(1,10000)
        D=d-2*U
        N=n-1
        C=D-N
        assert C>0
        a=[x*x/(1-2*x) for x in v]
        scores=[Q(1),Q(2),Q(3),Q(5),Q(7)]
        seed=[]
        for i,y in enumerate(v):
            weight=[Q(1),scores[i%5]/7,int(y<t),int(y>=t),int(i>=d-8)][mode]
            seed.append(a[i]*weight)
        pay=sum((d-2*T-N*(1-2*y))*u for y,u in zip(v,seed))
        if not pay:continue
        scale=min(Q(1),target*(d-2*T)*loss/(k*pay))
        u=[p*scale for p in seed]
        assert all(0<=r<=p for p,r in zip(a,u))
        w=sum(u)
        first=sum(x*p for x,p in zip(v,u))
        assert (d-2*T-N)*w+2*N*first<=(d-2*T)*loss/k
        assert C*w+2*N*first<=D*W/k
        M=(1-2*L/d)**2*W/k
        sq=sum(p*max(Q(0),L/(d*x)-1)**2 for x,p in zip(v,u) if x)
        assert w*max(Q(0),L*w/(d*first)-1)**2<=sq<=M
        y=min(v)*Q(r,8)
        old=D*W/(k*(C+2*N*y))
        a0,b0=z.deficit_mean(F(L),F(U),F(W),F(y),F(old))
        mean,total=(Q(int(p.numerator),int(p.denominator)) for p in (a0,b0))
        assert y<=mean<=L/d and w<=total<=old
        for x in (max(v),max(v)+Q(1,100),Q(2,5)):
            cost=sum((x-y)*p for y,p in zip(v,u))
            assert cost<=total*(x-mean)<=(x-y)*old
            counts['weighted cost']+=1
        # Remove one lowest label from the exchange sum. The numerator
        # is computed from the raw labels and from their aggregate.
        x=max(v)
        index=v.index(min(v))
        low=v[index]
        ceiling=(low+t)/2
        for m in (N,N-2,N//2):
            kept=[i for i in range(d) if i!=index]
            direct=x*(T-low-m*x)+sum((x-v[i])*(v[i]+2*(a[i]-u[i]))
                                         for i in kept)
            full=2*x*T-m*x*x-(1-2*x)*sum(a)-2*sum((x-p)*h for p,h in zip(v,u))
            assert direct==full-2*x*low+(1-2*x)*a[index]+2*(x-low)*u[index]
            coarse=x*(2*T-2*ceiling)-m*x*x-(1-2*x)*(T*T/(d-2*T)+W/k)
            coarse-=2*(x-mean)*total
            assert coarse<=direct
            exact_den=d-1-2*(T-low)-m*(1-2*x)
            outer_den=d-1-2*(T-ceiling)-m*(1-2*x)
            assert 0<exact_den<=outer_den
            if coarse>=0:assert coarse/outer_den<=direct/exact_den
            counts['trimmed exchange']+=1
        if mean>y:counts['raised mean']+=1
        if total<old:counts['reduced total']+=1
        if not min(v):counts['zero minimum']+=1
        counts['profiles']+=1
        counts['coordinates']+=d


def main():
    counts=Counter()
    for d,n in ((65,18),(69,19),(74,20),(79,21),(84,22),(89,23),(94,24),
                (110,27),(121,29)):
        audit(d,n,counts)
    assert min(counts['raised mean'],counts['reduced total'],counts['zero minimum'])>0
    print('PASS',dict(counts))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main()
