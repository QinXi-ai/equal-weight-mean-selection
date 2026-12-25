"""Independent rational checks for two-candidate allocation.
The identities tested do not assume feasible covariances for the tiny audit cases.
The large-n existence proof is in TWO_CHOICES_ZH.md.
"""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,prod
from collections import Counter
from functools import lru_cache

def vec(i,n):return tuple(F(int(t==i)) for t in range(n))
def add(a,b,r=1):return tuple(x+r*y for x,y in zip(a,b))
def sub(a,b):return add(a,b,-1)
def mul(a,s):return tuple(x*s for x in a)
def avg(a,b):return mul(add(a,b),F(1,2))
def outer(M,a,b,r=1):
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:M[i][j]+=r*x*y
def pair(M,a,b,r=1):
    outer(M,a,b,r)
    outer(M,b,a,r)
def matrix(m):return [[F(0)]*m for i in range(m)]
def accumulate(X,Y,p):
    for i,row in enumerate(Y):
        for j,y in enumerate(row):
            X[i][j]+=p*y

def node(m,n,l,h):
    theta=F(n,m)
    rho=F(n,m-n)
    den=1-theta*(l+h)
    a=(l+h-4*theta*l*h)/(2*den)
    c=(1-2*theta)*(l+h)/(2*den)
    y=(a+c)/2
    D=(a-c)/(2*rho)
    assert 0<=D<=min(y,1-y)
    assert y-D==(1-2*theta)*l*h/den
    assert 1-y-D==(1-l)*(1-h)/den
    assert D-y*(1-y)-rho*rho*D*D==(1-2*theta)*(l-h)**2/(4*den**2)
    return y,D

def expected(m,n,yd,w):
    # Ungrouped formula for actual virtual moments. Capture only full K, K K^T.
    k=len(yd)
    theta=F(n,m); eta=F(n-1,m-1); rho=F(n,m-n)
    b=1-eta;kap=2*b-1-b/n
    x=[theta*(y+rho*D) for y,D in yd]
    z=[eta*(y-rho*D) for y,D in yd]
    X=n-sum(x)-(m-k)*theta
    Z=n-b-sum(z)-(m-k)*eta
    x.extend(theta+X*v for v in w[k:])
    z.extend(eta+Z*v for v in w[k:])
    mu=tuple(((1+b/n)*x[i]+z[i])/2 for i in range(m))
    M=matrix(m)
    for i in range(m):M[i][i]+=b*x[i]
    pair(M,x,z,F(1,2))
    for i in range(k):
        d=x[i]*z[i]+(kap*x[i]-z[i])/2
        r=sub(vec(i,m),w)
        outer(M,r,r,-d)
    assert [sum(row) for row in M]==[n*v for v in mu]
    return mu,M

def condition(m,n,yd,cand,threshold,brute):
    k=len(yd)
    theta=F(n,m); c=F(n*(n-1),m*(m-1)); rho=F(n,m-n)
    t=F(n-2,m-2);u=1-t
    unit=[vec(i,m) for i in range(m)]
    base=unit.copy()
    A=[];W=[];R=[]
    for i,(y,D) in enumerate(yd):
        g,h=cand[i]
        Y=avg(unit[g],unit[h])
        Z=sub(unit[i],Y);R.append(Z)
        base[i]=add(Y,Z,y)
        A.append([add(mul(Z,D/2),sub(unit[l],Y),-(1-y)/2) for l in (g,h)])
        W.append([])
        for l in (g,h):
            eligible=[j for j in range(k) if i!=j and l in cand[j]]+[l]
            if len(eligible)<=threshold:eligible=[l]
            W[i].append(tuple(F(int(a in eligible),len(eligible))for a in range(m)))
    # Simplified target for this candidate list, before candidate averaging.
    M=matrix(m)
    mu=(F(0),)*m
    for i in range(m):
        mu=add(mu,base[i],theta)
        for j in range(i):pair(M,base[j],base[i],c)
        if i<k:
            mu=add(mu,R[i],theta*yd[i][1]/(m-1))
            for j in range(i):pair(M,R[j],R[i],-c*rho*rho*yd[i][1]*yd[j][1])
            for r in range(2):pair(M,A[i][r],unit[cand[i][r]],c)
    if brute:
        # Independently average conditional means over all proposal subsets.
        raw=matrix(m);means=(F(0),)*m
        for S in combinations(range(m),n):
            p=F(1,comb(m,n))
            b=base.copy()
            for i in S:
                if i<k:
                    for r in (0,1):
                        L=(sum(W[i][r][a] for a in S)-t)/u
                        b[i]=add(b[i],A[i][r],L)
                assert sum(b[i])==1 and min(b[i])>=0
                means=add(means,b[i],p)
            for i,j in combinations(S,2):pair(raw,b[i],b[j],p)
        assert mu==means
        # Add the requested mean conditional covariance for each proposed low pair.
        for i,j in combinations(range(k),2):
            pair(raw,R[i],R[j],-c*rho*rho*yd[i][1]*yd[j][1])
            for r in (0,1):
                pair(raw,A[i][r],sub(unit[cand[i][r]],base[j]),c*W[i][r][j])
                pair(raw,A[j][r],sub(unit[cand[j][r]],base[i]),c*W[j][r][i])
                for s in (0,1):
                    a=W[i][r];b=W[j][s]
                    dot=sum(x*y for x,y in zip(a,b))
                    LL=a[j]*b[i]+t/u*((m-2)*dot-(1-a[j])*(1-b[i]))/(m-3)
                    pair(raw,A[i][r],A[j][s],-c*LL)
        assert M==raw
    for i in range(m):M[i][i]+=mu[i]
    return mu,M

def audit(m,n,yd,wp,brute):
    k=len(yd)
    w=(F(0),)*k+wp+(F(0),)*(m-k-len(wp))
    mu,U=expected(m,n,yd,w)
    M=matrix(m)
    mean=(F(0),)*m
    count=0
    for a in product(range(k,k+len(wp)),repeat=2*k):
        cand=list(zip(a[::2],a[1::2]))
        p=prod(w[j] for j in a)
        check=brute and count<12
        b,T=condition(m,n,yd,cand,0,check)
        if check:
            for threshold in (1,2,k):
                assert condition(m,n,yd,cand,threshold,True)==(b,T)
        accumulate(M,T,p)
        mean=add(mean,b,p)
        count+=1
    assert M==U and mean==mu
    return count

def tests():
    if not __debug__:raise RuntimeError("Run without -O")
    count=0;meshes=0
    for m,n in [(5,2),(7,3),(10,4),(11,5),(20,4),(27,8)]:
        for L in [1,2,4,10,50,100]:
            for a in range(L):
                y,D=node(m,n,F(a,L),F(a+1,L))
                assert D*D/(y*(1-y))<=F(1,4)+3*(F(n,m-n)**2+(1-2*F(n,m))**(-1)/(4*L*L))
                meshes+=1
        yd=[node(m,n,F(a,3),F(a+1,3)) for a in range(3)]
        p=(F(1,3),F(2,3))
        count+=audit(m,n,yd,p,m<=7)
        count+=audit(m,n,yd[:2],(F(1,2),F(1,5),F(3,10)),m<=7)
        count+=audit(m,n,[node(m,n,F(0),F(1)),node(m,n,F(2,5),F(2,5))],p,m==7)
    print("PASS two-choice identities",count,"candidate lists",meshes,"mesh nodes, explicit subset tests at m=5,7")
if __name__=="__main__":tests()
