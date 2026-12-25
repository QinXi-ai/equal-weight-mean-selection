"""Exact independent verification of the projected witness in WEIGHTED_CAP_ZH.md.

Represent a projection after positive diagonal similarity. All minors, the
Hadamard matrix of pair terms, and inclusion probabilities are rational.
"""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from math import ceil
from audit_pair_cap import det,dot


def diag(x):
    return [[a*int(i==j) for j in range(len(x))] for i,a in enumerate(x)]


def combine(A,B,c=1):
    return [[u+c*v for u,v in zip(x,y)]for x,y in zip(A,B)]


def projection(q):
    n=len(q)
    assert all(0<=p<=1 for p in q) and sum(q)%1==0
    if not n:return [],[]
    if q[0] in (0,1):
        R,w=projection(q[1:])
        return [[q[0]]+[F(0)]*(n-1)]+[[F(0)]+x for x in R],[F(1)]+w
    if q[1] in (0,1):
        # Freeze the second row. The first two entries can be interchanged.
        V,w=projection([q[1],q[0]]+q[2:])
        f=[1,0]+list(range(2,n))
        return [[V[i][j]for j in f]for i in f],[w[i]for i in f]
    if sum(q[:2])>1:
        U,w=projection([1-x for x in q])
        return combine(diag([F(1)]*n),U,-1),w
    a,b=q[:2]
    V,w=projection([a+b]+q[2:])
    f=[0]+list(range(n-1))
    t=[a/(a+b),b/(a+b)]+[F(1)]*(n-2)
    return [[V[f[i]][f[j]]*t[j]for j in range(n)]for i in range(n)],[w[f[i]]*t[i]for i in range(n)]


def law(q):
    # Verify all marginal, pair and prefix assertions by direct enumeration.
    p=q+[ceil(sum(q))-sum(q)]
    N=len(p)
    I=range(N)
    R,w=projection(p)
    assert min(w)>0
    for i in I:
        assert R[i][i]==p[i]
        for j in I:
            assert w[i]*R[i][j]==w[j]*R[j][i]
            assert sum(R[i][k]*R[k][j]for k in I)==R[i][j]
    M=[[R[i][j]*R[j][i]for j in I]for i in I]
    assert all(sum(v)==u and min(v)>=0 for u,v in zip(p,M))
    n=len(q)
    atoms=[]
    for J in combinations(I,int(sum(p))):
        prob=det([[R[i][j]for j in J] for i in J])
        assert prob>=0
        if prob:
            x=[int(i in J)for i in I]
            assert all(abs(sum(x[:k])-sum(p[:k]))<1 for k in range(1,N+1))
            atoms.append((prob,x[:n]))
    assert sum(a for a,x in atoms)==1
    for i in range(n):
        assert sum(a*x[i]for a,x in atoms)==q[i]
        for j in range(i):
            assert sum(a*x[i]*x[j]for a,x in atoms)==p[i]*p[j]-M[i][j]
    return [(v[:n]) for v in M[:n]],atoms


def psd(X):
    while X:
        d=X[0][0]
        assert d>=0
        if d==0:
            assert not any(X[0])
            X=[x[1:]for x in X[1:]]
        else:
            X=[[a-b*v[0]/d for a,b in zip(v[1:],X[0][1:])]for v in X[1:]]


def audit(p,c,rng):
    n=len(p)
    I=range(n)
    L=max(c[1],c[0]*(1-p[0]))
    mu=dot(c,p)
    if sum(c)-mu<=L:return 0
    sat={0}
    while True:
        r=(mu+L-sum(c[i]for i in sat))/sum(c[i]*p[i]for i in I if i not in sat)
        assert r>=1
        more={i for i in I if i not in sat and r*p[i]>=1}
        if not more:break
        sat.update(more)
    q=[F(1) if i in sat else r*p[i]for i in I]
    assert dot(c,q)==mu+L
    M,atoms=law(q)
    assert all(dot(c,x)<mu+c[0]+c[1]for prob,x in atoms)
    U=[(a-b)/a for a,b in zip(q,p)]
    y=[w*(a-b)for w,a,b in zip(c,q,p)]
    A=combine([[c[i]*M[i][j]*c[j]for j in I]for i in I],
              diag([c[i]*(L*q[i]-dot(M[i],c))for i in I]))
    assert all(dot(row,U)==L*v for row,v in zip(A,y))
    psd(combine(A,[[a*b for b in y]for a in y],-1))
    z=[F(rng.randrange(-5,7))for i in I]
    z=[x-dot(z,[u*w for u,w in zip(p,c)])/mu for x in z]
    Q=[[-w*v*(a-b)**2/2 for b,v in zip(z,c)]for a,w in zip(z,c)]
    f=sum(c[i]*p[i]*z[i]**2 for i in I)
    moment=0
    for prob,x in atoms:
        t=dot(c,x)-mu
        v=[a-b for a,b in zip(x,p)]
        a=dot([x[i]*c[i]for i in I],z)**2-t*sum(x[i]*c[i]*z[i]**2 for i in I)
        assert sum(v[i]*dot(row,v)for i,row in enumerate(Q))==a+t*f
        moment+=prob*a
    assert moment==dot(z,y)**2-sum(z[i]*dot(row,z)for i,row in enumerate(A))<=0
    return len(atoms)


def tests():
    rng=Random(9994)
    checks=atoms=0
    for n in range(2,9):
        for a in range(30):
            p=[F(rng.randrange(1,20),20)for i in range(n)]
            c=sorted([F(rng.randrange(1,15)) for i in range(n)],reverse=True)
            if a%5==0:c[0]*=30
            if a%5==1:c=[F(1)]*n
            m=audit(p,c,rng)
            checks+=int(m>0)
            atoms+=m
    print('PASS weighted ceilings and exact projected witnesses',checks,'laws',atoms,'atoms',flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    tests()
