"""Analytic cluster construction. Rational parameter tests and moment checks.
No optimizer. The proof for all n,m is in CLUSTER_ZH.md.
"""
from fractions import Fraction as F
from math import comb
from functools import lru_cache
from itertools import product
from collections import Counter
import sys

def fac(x):return x*(x-1)

@lru_cache(4096)
def params(m,n):
    assert 2<=n and m>2*n
    theta=F(n,m)
    eta=F(n-1,m-1)
    c=theta*eta
    t=F(n-2,m-2)
    y=F(n-2,m-n)
    lam=F(m-2,2*(m-n))
    q=n-1+n%2
    u=1-t
    w=F(fac(m-n),fac(m-2))
    r=F(n*n,4*(m-n)**2)
    xi=F(n-2,4*(m-3)*(m-n))
    D2=q*(r-xi)/w
    B=m*xi+(r-xi)*(3-u/w)
    assert D2>=0 and B>=0 and D2*w/q+xi==r
    return theta,eta,c,t,y,lam,q,u,w,r,xi,D2,B

def sufficient(m,n):
    _,_,_,t,y,_,_,u,_,_,_,D2,B=params(m,n)
    cap=(1-7*y-4*B/u)/2
    return cap>=0 and D2<=cap*cap

def bound(n):
    # Lowest m satisfying the easy, monotone majorant, via rational inequalities.
    def feasible(m):
        z=F(n,m-n)
        gap=1-7*z-(z+2*z*z)*(1+z)
        return gap>=0 and gap**2>=n*z*z*(1+z)**2
    from math import isqrt
    l=2*n
    h=isqrt(n**3)+10*n+1
    assert feasible(h)
    while h-l>1:
        j=(h+l)//2
        if feasible(j):h=j
        else:l=j
    assert sufficient(h,n)
    return h

def hyp(m,n,s):
    return ((v,F(comb(s,v)*comb(m-s,n-v),comb(m,n))) for v in range(max(0,n+s-m),min(n,s)+1))

def mean(s,v,lam):
    return F(v,s)*(1+lam*(s-v))

def diag(m,n,s):
    theta,eta,c,t,gamma,lam,q,u,w,r,xi,D2,B=params(m,n)
    ex=F(0); indep=F(0); top=F(0)
    gainlower=F(0);gainfactor=F(0)
    for v,p in hyp(m,n,s):
        ex+=p*mean(s,v,lam)
        if v<2:continue
        a=F(s-v,s)
        y=F(1,s)+lam*a
        indep+=p*fac(v)*(y*y-D2*a*a/q)
        top+=p*fac(v)*y*int(s!=v)
        h=F(2*(v//2),fac(v))
        gainlower+=p*fac(v)*h*(F(4-v,4*s)+(F(1,4)-gamma/2)*a)
        gainfactor+=p*fac(v)*h*a/2
    assert ex==theta*(s-F(m*(s-1),2*(m-1)))
    target=c*(F(1,4)-r)*fac(s-1)
    assert target<=top
    assert indep-target==c*(s-1)*(F(1,2)+F(s-2,s)*B)
    if sufficient(m,n):
        assert gainlower>=indep-target and (gainlower-indep+target)**2>=D2*gainfactor**2

def cross(m,n,a,b):
    theta,eta,c,t,gamma,lam,q,u,w,r,xi,D2,B=params(m,n)
    v=F(0)
    for i,p in hyp(m,n,a):
        if not i:continue
        for j,p2 in hyp(m-a,n-i,b):
            if not j:continue
            v+=p*p2*(mean(a,i,lam)*mean(b,j,lam)-D2*F(i*j*(a-i)*(b-j),q*a*b))
    assert v==c*(F((a+1)*(b+1),4)-r*(a-1)*(b-1))

def assignments(m,n,k,weight):
    # Directly average conditional high moments over all assignments.
    from universal import target
    theta,eta,c,_,_,_,_,_,_,r,*_=params(m,n)
    h=len(weight)
    assert k+h<=m and sum(weight)==1
    Y=[F(1)]+[F(0)]*(h+h*(h+1)//2)
    for v in product(range(h),repeat=k):
        count=Counter(v)
        mass=F(1)
        for a in v:mass*=weight[a]
        for i in range(h):
            Y[1+i]+=mass*theta*(1+F(m-2,2*(m-1))*count[i])
        z=h+1
        for i in range(h):
            a=count[i]
            for j in range(i,h):
                b=count[j]
                Y[z]+=mass*c*((F(1,4)-r)*fac(a) if i==j else (1+F(a+b,2)+(F(1,4)-r)*a*b))
                z+=1
    # The omitted m-k-h labels have high weight zero. The following
    # expansion is evaluated directly on the ungrouped count coordinates.
    tau=F(n,2*(m-n))
    b=1-eta;alpha=1+b/n;kap=2*b-alpha
    X=k*(theta-tau);V=k*(eta-kap*tau)
    xx=[theta+X*v for v in weight];zz=[eta+V*v for v in weight]
    mu=[(alpha*t+z)/2 for t,z in zip(xx,zz)]
    assert Y[1:h+1]==mu
    z=h+1
    for i in range(h):
        for j in range(i,h):
            a=(xx[i]*zz[j]+xx[j]*zz[i])/2-k*kap*tau*tau*weight[i]*weight[j]
            if i==j:a+=b*xx[i]-mu[i]
            assert Y[z]==a
            z+=1

def tests():
    if not __debug__:raise RuntimeError("Run without -O")
    for n in list(range(2,201))+[1000,10000,1000000,10**9]:
        m=bound(n)
        assert sufficient(m,n)
    nd=nc=na=0
    for n in range(2,13):
        for m in (2*n+1,3*n,5*n+1,bound(n),bound(n)+1):
            for s in range(1,m+1):
                diag(m,n,s);nd+=1
            for s in sorted(set([1,2,3,n,m//3,m//2,m-1])):
                for b in sorted(set([1,2,3,n,m//3,m//2,m-s])):
                    if s+b<=m:
                        cross(m,n,s,b);nc+=1
            for k in range(min(6,m-2)):
                assignments(m,n,k,(F(1,6),F(1,3),F(1,2)));na+=1
    for n in (40,60,100,1000):
        m=bound(n)
        for s in (1,2,3,4,10,11,n//2,n,m//3,m//2,m-1,m):
            diag(m,n,s);nd+=1
    print("PASS analytic cluster identities",nd,"diagonals",nc,"crosses",na,"assignment tests")
    for n in [4,7,8,10,20,50,100,1000,10000,1000000]:print("n",n,"easy bound m>=",bound(n))
if __name__=='__main__':tests()
