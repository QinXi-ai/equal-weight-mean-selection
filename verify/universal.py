"""Exact linear systems for the threshold and Bernstein construction.
This file defines the data checked by the replay. No optimizer is used here.
"""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement as multisets
from verify_lift94 import partitions
from verify_tail94 import grouped, hull, node

def sums_exact(caps,remaining):
    if len(caps)==1:
        if remaining<=caps[0]:yield (remaining,)
        return
    for j in range(min(remaining,caps[0])+1):
        for rest in sums_exact(caps[1:],remaining-j):yield (j,)+rest

@lru_cache(160)
def basic(k,l,n):
    groups=k+l
    cuts=len(k)
    atoms=tuple(sums_exact(k+(n,)*len(l),n))
    rows=[[1]*len(atoms)]
    rows.extend([a[i]for a in atoms]for i in range(len(groups)))
    for i,h in enumerate(groups):
        for j in range(i,len(groups)):
            if i==j and i<cuts and h==1:continue
            rows.append([a[i]*(a[j]-(i==j))for a in atoms])
    slack=0
    for i,h in enumerate(groups):
        if i<cuts or h<2:continue
        row=[]
        for a in atoms:
            q,r=divmod(a[i],h)
            row.append(h*q*(q-1)+2*r*q)
        for v in rows:v.append(0)
        rows.append(row+[0]*slack+[1])
        slack+=1
    return tuple(map(tuple,rows)),len(atoms)

def target(prof,parts,b,n):
    """Rational or real b. prof includes zeros. Omits empty labels in the LP."""
    one=F(1) if isinstance(b,F) else 1.
    D=sum(parts)
    assert D>1
    lo=Counter(pair for pair in prof if pair!=(0,0))
    hi=Counter(parts)
    k,l=tuple(lo.values()),tuple(hi.values())
    x=tuple(t for t,z in lo)
    a=len(k)
    h=k+l
    alpha=1+b/n
    K=2*b-alpha
    theta=(1-b)/(1-b/n)
    eta=(1-b/n)*theta
    z=tuple(K*s for t,s in lo)
    r=tuple(hi)
    u=n-sum(c*t for c,t in zip(k,x))-theta*len(parts)
    v=n-b-sum(c*s for c,s in zip(k,z))-eta*len(parts)
    e=[x[i]*z[i]+(K*x[i]-z[i])/2 for i in range(a)]
    q=u*v-sum(c*w for c,w in zip(k,e))
    w=[one*c/D for c in r]
    def second(i,j,same=False):
        return one*r[i]*(r[j]-same)/(D*(D-1))
    mu=[(alpha*t+s)/2 for t,s in zip(x,z)]+[theta+(alpha*u+v)*p/2 for p in w]
    diag=[0]*a+[(eta*u+theta*v+(K*u-v)/2)*p+q*second(i,i,True) for i,p in enumerate(w)]
    def cross(i,j):
        if j<a:
            return (x[i]*z[j]+x[j]*z[i])/2
        j-=a
        if i<a:
            return (eta*x[i]+theta*z[i]+(x[i]*v+u*z[i]+2*e[i])*w[j])/2
        i-=a
        return theta*eta+(eta*u+theta*v)*(w[i]+w[j])/2+q*second(i,j)
    Y=[one]+[n0*p for n0,p in zip(h,mu)]
    for i,s in enumerate(h):
        for j in range(i,len(h)):
            if j==i and i<a and s==1:continue
            f=cross(i,j) if i!=j or s>1 else 0
            if isinstance(b,F):
                assert f>=0
            Y.append(s*(h[j]-(i==j))*f+(i==j)*s*diag[i])
    Y.extend(h[i]*diag[i] for i in range(a,len(h)) if h[i]>1)
    A,count=basic(tuple(min(v,n) for v in k),tuple(min(v,n) for v in l),n)
    if isinstance(b,F):
        assert all(isinstance(y,F) and y>=0 for y in Y)
    assert len(A)==len(Y)
    return A,Y,count

def cases(d,n,b,D,grid):
    assert grid[0]==0 and grid[-1]==(1-b)/(1-b/n)
    if isinstance(b,F):
        nodes=hull(grid)
    else:
        nodes=[node(grid[0])]+[((a+c-4*a*c)/(2*(1-a-c)),(a+c)/(2*(1-a-c))) for a,c in zip(grid,grid[1:])]+[node(grid[-1])]
    for L in range(1,min(D,d+1)+1):
        for prof in multisets(nodes,d+1-L):
            for parts in partitions(D,L):
                yield L,prof,parts
