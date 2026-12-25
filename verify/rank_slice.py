"""Exact identities for the equal-ratio slice used at (40,14).

The convex-slice argument and boundary construction are proved in
RANK_SLICE_ZH.md. The checks below test the constants and two elementary
univariate identities. No optimization is part of these checks.
"""
from fractions import Fraction as F
from itertools import product


def check(d,n,b):
    assert (d,n,b)==(40,14,F(7,10))
    theta=(1-b)/(1-b/n)
    alpha=1+b/n
    k=2*b-alpha
    scale=F(d,n)
    assert scale*alpha==3 and scale*k==1
    assert theta==F(6,19)<F(1,3)
    assert F(d*(d-1),n*(n-1))==scale**2*alpha
    assert scale*(alpha-b)==1 and scale*b==2
    # S_max=14-sqrt(147+q^2), 147+q^2<=169 whenever S>1.
    assert 147==3*n*n//4 and 147>12**2
    # For 0<=q<=1, V_min - q(1-q) = 26 sqrt(147+q^2) - 315 - q.
    assert 1-13**2-147==-315
    assert [26**2*147-315**2,-630,26**2-1]==[3*7**2,-6*7*15,3*15**2]
    # V_min(q) is increasing up to sqrt(22), and V_min(1)>=1/4.
    assert 26**2*148>=(315+F(1,4)+1)**2


def audit():
    import projected_laws as pl
    from preceding import check_branch
    d,n,b=40,14,F(7,10)
    check(d,n,b)
    assert check_branch(d,n,6)==check_branch(d,n,7)==(b,b)
    theta=F(6,19)
    points=[pl.node(i*theta/30) for i in range(31)]
    def pair(t,f):return (3*t+f)/2,(3*t-f)/2
    for x in points:
        p,c=pair(*x)
        assert 0<=c<=min(p,1-p) and p*(1-p)+c*c==2*c
    count=0
    for x,y in product(points,repeat=2):
        p,c=pair(*x)
        q,a=pair(*y)
        rhs=pl.coefficients(n,b,1,d,(x,y),(n-1,1))
        assert rhs==[1,(n-1)*p,q,(n-1)*(n-2)*(p*p-c*c),(n-1)*(p*q-c*a)]
        count+=1
    # Exhaust all rational boundary sums on a grid, including equality.
    cases=0
    for i,j in product(range(101),repeat=2):
        u,v=F(i,100),F(j,100)
        s=u+v
        delta=(u-v)%1
        if not F(1,2)<=s<=1 or s*(1-s)<delta*(1-delta):continue
        probs=2*u*v,u*(1-2*v),v*(1-2*u),1-u-v+2*u*v
        assert min(probs)>=0 and sum(probs)==1
        assert probs[0]+probs[1]==u and probs[0]+probs[2]==v
        cases+=1
    print('PASS equal-ratio slice',d,n,b,'pairs',count,'boundary sums',cases)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    audit()
