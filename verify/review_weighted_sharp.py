"""Rational checks of the weighted conditional projection proof.

All output atoms are enumerated. The final witness Laplacian is computed
directly from these atoms, independently of the analytic bounds.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,floor
from random import Random
from audit_weighted_cap import law,psd,dot


def laplace(T):
    return [[int(i==j)*sum(row)-x for j,x in enumerate(row)]
            for i,row in enumerate(T)]


@lru_cache(maxsize=4096)
def project(q,c):
    assert all(0<=x<=1 for x in q)
    assert len(q)==len(c) and all(0<x<=1 for x in c)
    I=range(len(q))
    order=sorted(I,key=lambda i:-c[i])
    inv=[order.index(i) for i in I]
    _,sub=law([q[i] for i in order])
    atoms=[(w,[x[i] for i in inv]) for w,x in sub]
    k=K=u=F(0)
    for i,ix in enumerate(order):
        dx=c[ix]-(c[order[i+1]] if i+1<len(c) else 0)
        u+=q[ix]
        k+=dx*floor(u)
        K+=dx*ceil(u)
    m=dot(c,q)
    assert k<=m<=K and K-k<=1
    assert all(k<=dot(x,c)<=K for w,x in atoms)
    if m:
        w=[x*y for x,y in zip(c,q)]
        V=[[c[i]*c[j]*sum(r*(x[i]-q[i])*(x[j]-q[j])
                           for r,x in atoms) for j in I] for i in I]
        L=laplace(V)
        psd([[int(i==j)*w[i]-V[i][j]-w[i]*w[j]/K for j in I] for i in I])
        psd([[int(i==j)*w[i]+L[i][j]-w[i]*w[j]/m for j in I] for i in I])
    return atoms,K


def verify(p,c,L,stats):
    assert not any(type(x) is float for x in p+c+[L])
    assert len(p)==len(c) and all(0<x<1 for x in p)
    mu=dot(c,p)
    assert L>=2 and (mu<=4 and L==2 or L*L==mu)
    radius=sum(x*min(v,1-v) for x,v in zip(c,p))
    if radius<=L:
        return
    I=range(len(p))
    H=set()
    while True:
        t=(L-sum(c[i]*(1-p[i]) for i in H))/sum(c[i]*p[i] for i in I if i not in H)
        new={i for i in I if t*p[i]>=1-p[i]}
        if new==H:break
        assert H<new
        H=new
    assert 0<t<1 and L*t>=1
    H=sorted(H)
    N=[i for i in I if i not in H]
    pp=[p[i] for i in N+H]
    cc=[c[i] for i in N+H]
    cn=tuple(c[i] for i in N)
    ch=tuple(c[i] for i in H)
    A=sum(c[i]*p[i] for i in N)
    P=sum(c[i]*(1-p[i]) for i in H)
    B,S,R=(1+t)*A,(1-t)*A,2*P
    assert P+t*A==L and B-S==2*L-R
    plus=tuple((1+t)*p[i] for i in N)
    low=tuple((1-t)*p[i] for i in N)
    high=tuple(2*(1-p[i]) for i in H)
    assert dot(cn,plus)==B and dot(cn,low)==S and dot(ch,high)==R
    out=[(w/2,x+[1]*len(H)) for w,x in project(plus,cn)[0]]
    t0=(2*L-1)/(2*L*L-2*L+1)
    if not H or P<=L-F(1,2):
        first,K=project(high,ch)
        assert K<=2*L
        conditional=bool(H) and S+K-R>1
        stats['high first' if conditional else 'separate']+=1
        stats['mass boundary']+=int(P==L-F(1,2))
        for w,y in first:
            s=S+dot(ch,y)-R if conditional else S
            assert 0<s<=B
            for u,x in project(tuple(p[i]*s/A for i in N),cn)[0]:
                out.append((w*u/2,x+[1-z for z in y]))
            stats['high changes mean']+=int(s!=S)
    elif t<=t0:
        assert R>2*L-1 and t<=R/(R+2)
        stats['low first']+=1
        for w,x in project(low,cn)[0]:
            s=R+dot(cn,x)-S
            assert R-1<=s<=R+1
            for u,y in project(tuple(v*s/R for v in high),ch)[0]:
                out.append((w*u/2,x+[1-z for z in y]))
            stats['low changes mean']+=int(s!=R)
    else:
        assert 2*(L*t-1)*(L-1)>=1-t
        stats['joint']+=1
        neg=low+tuple(1-v for v in high)
        out.extend((w/2,x) for w,x in project(neg,cn+ch)[0])
    assert sum(w for w,x in out)==1 and min(w for w,x in out)>0
    assert all(abs(dot(cc,x)-mu)<=L+1 for w,x in out)
    assert all(sum(w*x[i] for w,x in out)==pp[i] for i in I)
    V=[[cc[i]*cc[j]*(sum(w*x[i]*x[j] for w,x in out)-pp[i]*pp[j])
        for j in I] for i in I]
    psd(laplace(V))
    stats['laws']+=1
    stats['atoms']+=len(out)
    stats['tau boundary']+=int(t==t0)
    stats['large mean']+=int(L>2)


def examples():
    rng=Random(3881)
    stats=Counter()
    for n in range(6,10):
        for _ in range(25):
            p=[F(rng.randrange(3,12),12) for i in range(n)]
            c=[F(rng.randrange(7,13),12) for i in range(n)]
            if dot(c,p)<=4:
                verify(p,c,F(2),stats)
    for count,weight in ((4,F(1)),(5,F(4,5)),(5,F(31,35)),(5,F(9,10))):
        for upper in (F(5,8),F(13,20),F(2,3)):
            for t in (F(3,5),F(5,8),F(2,3),F(3,4)):
                A=(2-count*weight*(1-upper))/t
                p=[upper]*count+[A/3]*3
                c=[weight]*count+[F(1)]*3
                if A>0 and dot(c,p)<=4:
                    verify(p,c,F(2),stats)
    verify([F(3,4)]*2+[F(4,9)]*6,[F(1),F(3,5)]+[F(1)]*6,F(2),stats)
    for L in (F(9,4),F(7,3),F(5,2)):
        for upper in (F(7,10),F(5,7),F(3,4)):
            for C in (F(4),F(5),F(6)):
                rest=L*L-C*upper
                if rest<=0 or rest>=3:continue
                p=[upper]*int(C+1)+[rest/4]*4
                c=[F(1)]*int(C-1)+[F(3,5),F(2,5)]+[F(1)]*4
                verify(p,c,L,stats)
    for key in ('high first','separate','low first','joint','low changes mean',
                'high changes mean','tau boundary','mass boundary','large mean'):
        assert stats[key]>0,key
    print('PASS weighted conditional projection',dict(stats),
          'different projected laws',project.cache_info().misses)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    examples()
