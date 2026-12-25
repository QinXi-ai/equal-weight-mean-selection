"""Exact rational spot checks of the conditional projection construction."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,floor
from random import Random
from audit_weighted_cap import law,psd
from review_plain_sharp import sharp


@lru_cache(4096)
def atoms(q):
    M,sub=law(list(q))
    size=ceil(sum(q))
    if size:
        psd([[M[i][j]-p*r/size for j,r in enumerate(q)] for i,p in enumerate(q)])
    return sub


def audit(p,f,a,b,stats):
    m=sum(p)+f
    L,U=m-a,b-m
    assert min(L,U)>=1 and L*U>=m
    g=U/L
    alpha=g/(1+g)
    if sum(min(x,(1-x)/g) for x in p)<=L:
        return
    I=range(len(p))
    H=set()
    while True:
        t=(L-sum((1-p[i])/g for i in H))/sum(p[i] for i in I if i not in H)
        new={i for i in I if t*p[i]>=(1-p[i])/g}
        if new==H:
            break
        assert new>H
        H=new
    assert 0<t<1 and U*t>=1
    H=sorted(H)
    N=[i for i in I if i not in H]
    pp=[p[i] for i in N+H]
    delta=[min(t*v,(1-v)/g) for v in pp]
    plus=tuple((1+g*t)*p[i] for i in N)
    h=tuple((1-p[i])/alpha for i in H)
    B=b-f-len(H)
    assert B==sum(plus)>0 and sum(delta)==L and ceil(sum(h))<=b-a
    out=[((1-alpha)*w,x+[1]*len(H)) for w,x in atoms(plus)]
    for w,y in atoms(h):
        s=a-f-len(H)+sum(y)
        assert 0<=s<=B
        for u,x in atoms(tuple(v*s/B for v in plus)):
            out.append((alpha*w*u,x+[1-z for z in y]))
    assert sum(w for w,x in out)==1
    assert all(sum(x)+f in (a,b) for w,x in out)
    assert pp==[sum(w*x[i] for w,x in out) for i in I]
    cov=[[sum(w*x[i]*x[j] for w,x in out)-pp[i]*pp[j] for j in I] for i in I]
    assert all(sum(row)==U*d for row,d in zip(cov,delta))
    psd([[int(i==j)*sum(row)-z for j,z in enumerate(row)] for i,row in enumerate(cov)])
    stats['laws']+=1
    stats['atoms']+=len(out)
    stats['mixed groups']+=int(bool(H))
    stats['noninteger H']+=int(sum(h)%1>0)
    stats['variance equality']+=int(L*U==m)
    stats['frozen ones']+=int(f>0)
    stats['L=1']+=int(L==1)


def verify():
    stats=Counter()
    rng=Random(5152)
    for n in range(5,11):
        for _ in range(80):
            f=rng.randrange(2)
            p=[F(rng.randrange(1,12),12) for _ in range(n)]
            m=sum(p)+f
            a=floor(m)-1
            if a<1:continue
            b=ceil(m+m/(m-a))
            audit(p,f,a,b,stats)
    for h in (F(1,2),F(3,5),F(7,10),F(4,5),F(9,10)):
        for m in (2,3,4):
            p=[h]+[(m-h)/7]*7
            audit(p,0,m-1,2*m,stats)
    for k in range(1,9):
        for i in range(1,14*k+1):
            for a,b in sharp(i,k):
                if a==0:
                    assert b==ceil(F(i,k))+1
                    continue
                left,right=F(i-1,k),F(i,k)
                assert left-a>=1
                assert all((x-a)*(b-x)>=x for x in (left,right))
                assert any((x-a)*(b-1-x)<x for x in (left,right))
                stats['cells']+=1
    assert min(stats.values())>0
    print('PASS conditional projection and support cells',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
