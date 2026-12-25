"""Three neighboring sample sizes. Rational checks independent of the LP files."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial
from random import Random


def parameters(d, p, b, k):
    """Use k=2*b-1-b/n. A limit n=infinity is allowed here."""
    assert isinstance(b,F) and isinstance(k,F)
    assert p>=2 and 2*p+2<=d and b>0
    a=2*b-k
    c=F(p*(d-p),d*(d-1))/b
    r0=2*F(p,d)*c-a*c*c-F(p*(p-1),d*(d-1))
    assert r0>0
    def side(j):
        s=b*(d-1)/(d-2*j-1)
        h=F(p,d)-a*c+s*(c-F(j,d-1))
        delta=F(j*(j+1),d*(d-2*j-1))
        det=delta*k-(b*j/(d-2*j-1)-delta)**2
        assert det==r0*(2*s-a)-h*h and det>=0
        return s,h,det
    u,h,w=side(p-1)
    v,g,z=side(p)
    C=(u+v-a-h*g/r0)*(d-1)/(d*u*v)
    assert C>0
    return c,u,v,C,r0,h,g,w,z


def box(d,p,b,k):
    c,u,v,C,*_=parameters(d,p,b,k)
    # If C<1 then ordinary conditional probabilities still work up to
    # 1/(1+sqrt(1-C)). Here a rational lower bound suffices.
    rad=1/C if C>=1 else F(1,2)
    return c-rad/(d*u),c+rad/(d*v)


def rates(t,p,b,n):
    d=len(t)
    assert min(t)>=0 and sum(t)<=n and p+1<=n
    c,u,v,C,*_=parameters(d,p,b,2*b-1-b/n)
    r=tuple(d*u*max(c-x,0) for x in t)
    a=tuple(d*v*max(x-c,0) for x in t)
    return r,a,C


def sorted_ok(r,a,p,C):
    d=len(r)
    rad=1/C if C>=1 else F(1,2)
    return (sum(sorted(r,reverse=True)[:p])<=p*rad and
            sum(sorted(a,reverse=True)[:d-p])<=(d-p)*rad)


def probabilities(r,a,p,C):
    d=len(r)
    for k in (p-1,p,p+1):
        for A in combinations(range(d),k):
            y=sum(r[i] for i in A)
            z=sum(a[i] for i in A)
            Y=sum(r)-y
            Z=sum(a)-z
            if k==p-1:
                prob=Y*(1-C*Z/(d-p))/(d-p+1)
            elif k==p+1:
                prob=z*(1-C*y/p)/(p+1)
            else:
                prob=1-F(y,p)-F(Z,d-p)+C*(y*Z+z*Y)/(p*(d-p))
            yield A,prob/comb(d,k)


def literal(r,a,p,C):
    """Average the signed four-outcome rule over every ordering."""
    from collections import defaultdict
    d=len(r)
    result=defaultdict(F)
    for v in permutations(range(d)):
        i,j=v[p-1:p+1]
        s=C*r[i]*a[j]
        for A,w in [(v[:p-1],r[i]-s),(v[:p+1],a[j]-s),
                    (v[:p],1-r[i]-a[j]+s),(v[:p-1]+(j,),s)]:
            result[tuple(sorted(A))]+=w/factorial(d)
    return dict(result)


def replay(t,p,b,n,brute=False):
    d=len(t)
    k=2*b-1-b/n
    r,a,C=rates(t,p,b,n)
    assert sorted_ok(r,a,p,C)
    laws=dict(probabilities(r,a,p,C))
    if brute:
        assert laws==literal(r,a,p,C)
    assert sum(laws.values())==1 and min(laws.values())>=0
    mu=[F(0)]*d
    U=[[F(0)]*d for _ in range(d)]
    for A,w in laws.items():
        for i in A:
            mu[i]+=w
            for j in A:
                U[i][j]+=w
    c,u,v,C,R,h,g,w,z=parameters(d,p,b,k)
    for i in range(d):
        assert mu[i]==F(p,d)+(a[i]-r[i])/d
        for j in range(d):
            if i!=j:
                m=F(p*(p-1),d*(d-1))
                m+=(p*(a[i]+a[j])-(p-1)*(r[i]+r[j])
                    -C*(r[i]*a[j]+r[j]*a[i]))/(d*(d-1))
                assert U[i][j]==m
            x=t[i]-c
            y=t[j]-c
            residual=b*t[i]*int(i==j)-U[i][j]+mu[i]*t[j]+mu[j]*t[i]-(1+b/n)*t[i]*t[j]
            e=(R+(h if x<=0 else g)*x)*(R+(h if y<=0 else g)*y)
            if x*y>0:
                e+=(w if x<0 else z)*x*y
            assert residual*R==e
    return len(laws)


def interval_box(d,p,j,lo,hi,L,H):
    """b in [lo,hi], kappa=kap_j(b). Prove both sides and the size bounds.

    All polynomials tested below have degree at most two. For C, use the
    reduced ratio for the indicated branch, checked at six distinct points.
    """
    from rows import kap
    assert p-1<=j<=p and 0<lo<hi and 0<L<H
    def ratio(b):
        if j==p-1:
            return (d-1)*(b*d-p),p*(p*(d-p)-(p-1)*b*d)
        return (d-1)*(b*d-p-1),b*d*(d-1+p*(p-1))-p*(p+1)*(d-p)
    def tests_at(b):
        k=kap(d,j,b)
        a=2*b-k
        Z=F(p*(d-p),d*(d-1))
        rr=2*F(p,d)*Z*b-a*Z**2-F(p*(p-1),d*(d-1))*b*b
        q,z=ratio(b)
        return (rr, q-z, z, k-kap(d,2*p-1-j,b), Z-b*L, b*H-Z,
                z*(d-2*p+1)-q*d*(d-1)*(Z-b*L),
                z*(d-2*p-1)-q*d*(d-1)*(b*H-Z))
    for l in range(6):
        b=lo+(hi-lo)*l/5
        C=parameters(d,p,b,kap(d,j,b))[3]
        q,z=ratio(b)
        assert C*z==q
    def check(left,right,depth):
        mid=(left+right)/2
        triplets=zip(tests_at(left),tests_at(mid),tests_at(right))
        for i,(a,m,c) in enumerate(triplets):
            bound=min(a,c,2*m-(a+c)/2)
            if bound<0 or (i in (0,2) and bound==0):
                assert depth>0,(d,p,j,left,right,i,bound)
                return check(left,mid,depth-1)+check(mid,right,depth-1)
        return 1
    return check(lo,hi,20)


def intervals():
    from rows import interval, lim_bounds, slope, wval
    from preceding import root_bounds
    for d,p,j,n,stop,L,H in [(18,3,3,16,67,2106,2761),
                              (18,3,2,68,0,2121,2857),
                              (11,2,2,11,0,2200,3418)]:
        lo,hi=interval(d,j,n,stop,10)
        if (d,n)==(11,11):
            lo=F(6,11)
        assert lo<=(root_bounds(d,stop,j)[0] if stop else lim_bounds(d,j)[0])
        assert hi>=root_bounds(d,n,j)[1]
        assert slope(d,j,hi)<1
        assert wval(d,j,lo)*(stop or 1)<=(lo if stop else 0)
        assert wval(d,j,hi)*n>=hi
        assert lo>F(n,2*n-1) and hi<1 and n>p
        size=interval_box(d,p,j,lo,hi,F(L,10000),F(H,10000))
        print('PASS bridge d p j n stop bounds',d,p,j,n,stop,
              F(L,10000),F(H,10000),'pieces',size,flush=True)


def tests():
    assert __debug__
    rng=Random(3456)
    count=atoms=brute=0
    # Includes unequal profiles on the two sides and endpoints at the join.
    for d,n,p,b in [(6,4,2,F(2,3)),(8,5,2,F(2,3)),(9,4,2,F(2,3)),
                    (12,5,3,F(2,3)),(11,12,2,F(3,5)),(18,67,3,F(58523,100000)),
                    (18,68,3,F(58512,100000))]:
        k=2*b-1-b/n
        c,u,v,C,*_=parameters(d,p,b,k)
        left,right=box(d,p,b,k)
        for iteration in range(5):
            q=[F(1),-F(1),F(0)]+[F(rng.randint(-10,10),10) for _ in range(d-3)]
            if iteration==1:
                # When C>=1 an addition-only weight is negative, the final law is not.
                q=[-F(5,4),F(1)]+[F(0)]*(d-2)
            t=[c+x*((right-c) if x>=0 else (c-left)) for x in q]
            if sum(t)>n:continue
            check=iteration==1 and d<=8
            if iteration==1 and C>=1:
                r,a,z=rates(t,p,b,n)
                assert a[1]-z*r[0]*a[1]<0
            atoms+=replay(t,p,b,n,check)
            brute+=int(check)
            count+=1
    assert brute
    print('PASS three-layer laws and full Gram factors',count,'subsets',atoms,
          'permutation checks',brute,flush=True)
    intervals()


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    tests()
