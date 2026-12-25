"""Exact checks of PAIR_CAP_ZH.md and CLIQUE_ZH.md. Standard library only."""
from fractions import Fraction as F
from itertools import combinations
from random import Random


def dot(x,y):return sum(a*b for a,b in zip(x,y))


def det(A):
    n=len(A)
    a=[list(v)for v in A]
    z=F(1)
    for i in range(n):
        j=next((r for r in range(i,n)if a[r][i]),None)
        if j is None:return F(0)
        if j!=i:
            z=-z
            a[j],a[i]=a[i],a[j]
        w=a[i][i]
        z*=w
        for j in range(i+1,n):
            b=a[j][i]/w
            a[j]=[x-b*y for x,y in zip(a[j],a[i])]
    return z


def projected(m,k,l,rng):
    # A rational Householder reflection, with l unit diagonal entries.
    I=range(m)
    v=[0]*l+[rng.randint(1,8)for _ in range(m-l)]
    t=dot(v,v)
    U=[[F(i==j)-F(2*v[i]*v[j],t) for j in range(k)] for i in I]
    P=[[dot(x,y) for x in U] for y in U]
    assert all(dot(P[i],P[j])==P[i][j] for i in I for j in I)
    q=[P[i][i] for i in I]
    assert sum(q)==k and all(x==1 for x in q[:l])
    if min(q)<=0 or max(q[l:])==1:return 0
    a=F(1,3*k) if l else F(0)
    b=(1-l*a)/(k-l)
    assert a<=b
    p=[1-a if i<l else (1-b)*q[i] for i in I]
    assert sum(p)==k-1 and all(min(F(1),pi/(1-b))==qi for pi,qi in zip(p,q))
    law={S:det([U[j]for j in S])**2 for S in combinations(I,k)}
    assert sum(law.values())==1
    for i in I:
        assert sum(w for S,w in law.items()if i in S)==q[i]
        for j in range(i):
            assert sum(w for S,w in law.items()if i in S and j in S)==q[i]*q[j]-P[i][j]**2
    x=[F(rng.randint(-6,6))for _ in I]
    x=[r-dot(x,p)/(k-1)for r in x]
    assert dot(x,p)==0
    Q=[[F(-(u-v)**2,2) for u in x]for v in x]
    R=dot([v*v for v in x],p)
    for S in [(),*law]:
        d=[(i in S)-p[i]for i in I]
        assert sum(d[i]*dot(Q[i],d) for i in I)==sum(x[i] for i in S)**2+sum(d)*(R-sum(x[i]**2 for i in S))
    a=sum(w*(sum(x[i]for i in S)**2-sum(x[i]**2 for i in S))for S,w in law.items())
    b=dot(x,q)**2-sum(x[i]*x[j]*P[i][j]**2 for i in I for j in I)
    assert a==b<=0
    return len(law)


def clique(k,m):
    # Work at the largest radius allowed for this m.
    c=m*(k-1)
    e=c+2*(m-k-1)
    assert F(e-c,e+c)==F(m-k-1,k*m-k-1)
    count=0
    for a in range(1,m):
        b=m-a
        D=(a*(a-1)+b*(b-1))*c+2*a*b*e
        p=k*a*((a-1)*c+b*e)
        f=k*(k-1)*a*(a-1)*c
        L=max(0,k-b)
        R=min(k,a)
        assert L*D<=p<=R*D
        assert (L+R-1)*p-f-L*R*D>=0
        if a<k and b<k:
            assert (L+R-1)*p-f-L*R*D==a*b*((m-k)*(m-k-1)*c+(e-c)*(2*a*b-k*(m-k+1)))
        for j in range(k):
            u=k-1-j
            test=f-2*j*p+j*(j+1)*D
            assert test==c*(u*(u+1)*a*(a-1)+j*(j+1)*b*(b-1))-2*j*u*a*b*e
            assert test>=0
            count+=1
    return count


def tests():
    rng=Random(1913)
    n=checked=0
    for m in range(3,9):
        for k in range(2,m):
            for l in range(k-1):
                t=projected(m,k,l,rng)
                checked+=t
                n+=int(t>0)
    print('PASS rational projection distributions',n,'subsets',checked,flush=True)
    pairs=0
    for k in range(3,76):
        for m in sorted({(3*k+2)//2,2*k,2*k+1,3*k+7}):
            assert 2*m>=3*k+1
            pairs+=clique(k,m)
    print('PASS signed clique split, integer inequalities',pairs,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    tests()
