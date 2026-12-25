"""Rational tests for CATEGORICAL_ZH and ENERGY_CLIQUE_ZH."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
from random import Random
import energy_clique as ec


def variance(z):
    return ec.dot(z,z)


def cat(rng):
    total=0
    for i in range(120):
        u,v,t,w=[F(rng.randint(1,10),50)for j in range(4)]
        p,q=u/(u+v),t/(t+w)
        a,b=p*v,q*w
        assert a<=min(p,1-p) and b<=min(q,1-q)
        assert a*a/(p*(1-p)+a*a)==u*v/(1+u*v)
        assert a/(p*(1-p)+a*a)==(u+v)/(1+u*v)
        for (x,f),(y,g) in product([(1-p,-u),(p,v)],[(1-q,-t),(q,w)]):
            s=x*y*(1-f*g)
            assert s>=0 and s==x*y-(a*b if f*g>0 else -a*b)
            total+=1
    return total


def check(k,m,rng):
    l=m//k
    I=tuple(range(m))
    z=[(F(rng.randint(-6,6),220),F(rng.randint(-2,5),250))for i in I]
    y=[F(1)]*m
    rec=ec.criteria(k,y,z,l)
    assert rec
    assert rec['v']==(2+4*F(13,22))*(4*rec['B']*rec['R2']+rec['D']**2)/(1-rec['D'])**2
    W=[[ec.dot(x,v)for v in z]for x in z]
    hbar=sum(W[i][j] for i in I for j in I if i!=j)/(m*(m-1))
    C=1/(1-hbar)
    f=[(sum(row)-row[i]-(m-1)*hbar)/(m-2)for i,row in enumerate(W)]
    assert sum(f)==0
    alpha=(1-F(1,l))*F(m,m-2)
    beta=(1-F(1,l))**2*F(m-1,m-3)
    b=C/beta
    sets={}
    for S in combinations(I,l):
        fbar=sum(f[i]for i in S)/l
        zbar=[sum(z[i][r]for i in S)/l for r in range(2)]
        P={}
        for i in S:
            e=-(f[i]-fbar)*C/alpha
            d=[v-x for v,x in zip(z[i],zbar)]
            p=(1+e)/l
            assert p>0 and abs(e)<=rec['D']
            P[i]=(p,e,d)
        assert sum(x[0]for x in P.values())==1
        assert sum(x[1]for x in P.values())==0
        assert all(sum(x[2][r]for x in P.values())==0 for r in range(2))
        sets[S]=P
    checks=0
    # Enumerate all ordered pairs of disjoint groups. Relative to the pair,
    # the other groups play no role in the conditional probabilities.
    sums=[[F(0)]*m for i in I]
    n=0
    for S,P in sets.items():
        for J in combinations([i for i in I if i not in S],l):
            Q=sets[J]
            n+=1
            for i,(p,e,d) in P.items():
                row=0
                for j,(q,t,u) in Q.items():
                    a=p*q*(1-(b*ec.dot(d,u)+e*t)/((1+e)*(1+t)))
                    assert a==(1+e+t-b*ec.dot(d,u))/(l*l) and a>=0
                    sums[i][j]+=a
                    row+=a
                    checks+=1
                assert row==p
    assert n==comb(m,l)*comb(m-l,l)
    s,marginals=ec.moments(k,y,z)
    for i in I:
        assert sum(sums[i])*k/n==marginals[i]
        for j in I:
            if i!=j:assert sums[i][j]*k*(k-1)*s/n==1-W[i][j]
    return checks


def tests():
    rng=Random(998857)
    print('PASS categorical scalar joint cells',cat(rng),flush=True)
    print('PASS signed clique disjoint group contributions',
          sum(check(k,m,rng)for k,m in [(3,6),(3,7),(4,8),(3,9),(3,10)]),flush=True)
    # Sparse signed exceptions with k*R^2>1.
    k=256
    m=8*k
    z=[(F(1,12),),(F(-1,12),)]+[(F(0),)]*(m-2)
    y=[F(1)]*m
    for choice in [y,[F(1)if i%3==0 else F(3,4)for i in range(m)]]:
        t=ec.proof(k,choice,z)
        assert t and k*t['R2']>1 and t['gap']>0
        print('PASS sparse case k',k,'m',m,'l0',t['l0'],'k*R2',k*t['R2'],
              'k*E/Y',k*t['E']/t['Y'],flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    tests()
