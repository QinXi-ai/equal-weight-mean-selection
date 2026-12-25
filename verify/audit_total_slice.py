"""Independent rational test of the fixed-total moment deformation.

Solve a single linear system for M,w instead of summing the infinite
series. Differentiate the original a-equation, without using formula (6).
Only the standard library is needed.
"""
from fractions import Fraction as F
from random import Random
from itertools import combinations_with_replacement


def solve(A,b):
    n=len(A)
    a=[list(row)+[v] for row,v in zip(A,b)]
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        a[i],a[j]=a[j],a[i]
        q=a[i][i]
        a[i]=[F(t,q) for t in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                t=a[j][i]
                a[j]=[x-t*y for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]


def dot(v,w):
    return sum(x*y for x,y in zip(v,w))


def matvec(M,v):
    return [dot(row,v) for row in M]


def form(B,M):
    C=[matvec(M,row) for row in B]
    return [[dot(u,v) for v in B] for u in C]


def check(gamma,A,ratios):
    p=[(gamma-A*q)/(1-q*q) for q in ratios]
    a=[x*q for x,q in zip(p,ratios)]
    s=sum(a)
    G=s*(s-A)
    assert A>gamma>0 and 2*s>A and 4*G>=-gamma*gamma
    n=len(p)
    I=range(n)
    pairs=list(combinations_with_replacement(I,2))
    z=[u/s for u in a]
    t=[A-2*u for u in a]
    assert all(u>0 and v>0 and u*(gamma-u)==v*(A-v)
               for u,v in zip(p,a)) and min(t)>0
    d=[(gamma-2*p[i])/t[i] for i in I]
    r=[s*z[i]*(1-z[i])/t[i] for i in I]
    H=sum(r)
    B=[[((i==j)-r[i]/H)*d[j] for j in I] for i in I]
    # Unknowns are the upper triangle of M, followed by w.
    def unpack(x):
        M=[[F(0) for i in I] for j in I]
        for (i,j),q in zip(pairs,x):M[i][j]=M[j][i]=q
        return M,x[len(pairs):]
    def residual(x):
        M,w=unpack(x)
        U=form(B,M)
        g=matvec(B,matvec(M,d))
        return [M[i][j]-U[i][j]-sum(w[k]*((k==i)-z[i])*((k==j)-z[j]) for k in I)
                  for i,j in pairs]+[w[i]+g[i]/H for i in I]
    m=len(pairs)+n
    cols=[residual([F(j==k) for j in range(m)]) for k in range(m)]
    rhs=[F(0)]*len(pairs)+z
    x=solve(list(zip(*cols)),rhs)
    assert residual(x)==rhs
    M,w=unpack(x)
    assert min(w)>0 and sum(w)==1
    assert all(sum(u)==0 for u in M)
    # Sylvester via successive symmetric Schur complements.
    D=[row[:-1] for row in M[:-1]]
    while D:
        assert D[0][0]>0
        D=[[q-x[0]*v/D[0][0] for q,v in zip(x[1:],D[0][1:])] for x in D[1:]]
    # A=S-G/S. Differentiate a_i(A-a_i)=p_i(gamma-p_i)
    # to second order, taking one half of the sum over M.
    k=1+G/s**2
    u=[a[i]/t[i] for i in I]
    ds=[v/(1+k*sum(u)) for v in d]
    J=[[F(i==j)*d[i]-u[i]*k*ds[j] for j in I] for i in I]
    assert [sum(col) for col in zip(*J)]==ds
    C=form(J,M)
    cov=matvec(J,matvec(M,ds))
    var=dot(ds,matvec(M,ds))
    raw=[(C[i][i]-M[i][i]-k*cov[i]+a[i]*G*var/s**3)/t[i] for i in I]
    cs=sum(raw)/(1+k*sum(u))
    ca=[raw[i]-u[i]*k*cs for i in I]
    assert sum(ca)==cs and 2*s*cs+var==-1
    for i,j in pairs:
        if i!=j:assert M[i][j]-C[i][j]==ca[i]*a[j]+ca[j]*a[i]
    return len(pairs)-n


def tests():
    rng=Random(84615)
    cells=pairs=0
    for n in range(2,8):
        done=0
        for i in range(10000):
            gamma=F(rng.randint(3,10),10)
            A=gamma*F(rng.randint(101,145),100)
            ratios=[gamma/A*F(rng.randrange(1,60),60) for j in range(n)]
            s=sum(q*(gamma-A*q)/(1-q*q) for q in ratios)
            if 2*s<=A or 4*s*(s-A)<-gamma**2:continue
            pairs+=check(gamma,A,ratios)
            done+=1
            if done==5:break
        assert done==5
        cells+=done
    print('PASS total slice, rational drift systems',cells,'off-diagonal checks',pairs,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    tests()
