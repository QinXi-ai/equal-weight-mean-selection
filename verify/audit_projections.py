"""Independent rational checks for the projection argument and the guard.

The only finite part of the proof is in projection_guard.py. Here a second
method (quadratic derivative roots of the cubic) verifies that entire part.
The additional tests of analytic identities and sample targets are regression
checks. All sign decisions, including those at irrational roots, are exact.
"""
from fractions import Fraction as F
from math import isqrt, lcm
from random import Random
from itertools import combinations
from projection_guard import lower


def sign(x):
    return int(x>0)-int(x<0)


def sign_surd(x,y,D):
    """sign(x+y sqrt(D))."""
    if not y or not D:return sign(x)
    if not x or sign(x)==sign(y):return sign(y)
    return sign(x)*sign(x*x-y*y*D)


def check_cubic(b,d,n):
    t=(1-b)/(1-b/n)
    u=1-b/n
    # Test the original polynomial in x, before the change of variable.
    A=b*(n-2*t)
    B=-4*A-(d-1)*(b+n*(1-b)**2)
    C=4*A+(d-1)*(4*b+2*n*u*(1-b))
    D=-(d-1)*(4*b+n*u*u)
    scale=lcm(*(x.denominator for x in (A,B,C,D)))
    A,B,C,D=[int(v*scale)for v in (A,B,C,D)]
    assert D<0 and B<0 and C>0 and A>0
    assert A+t*(B+t*(C+t*D))>=0
    det=C*C-3*B*D
    if det<=0:return
    # The sole possible interior minimum is x=(C-sqrt(det))/(-3D).
    r=-3*D
    if sign_surd(C*t.denominator-r*t.numerator,-t.denominator,det)>=0:return
    # Horner evaluation of r^3 times the cubic in Z[sqrt(det)].
    p,q=D,0
    for i,s in enumerate((C,B,A),1):
        p,q=p*C-q*det+s*r**i,q*C-p
    assert sign_surd(p,q,det)>=0,(d,n,b)


def second_guard():
    count=0
    for d in range(4,400):
        for n in range(4,d):
            if 4*n<=d+1:continue
            b=lower(d,n)
            assert F(n,2*n-1)<b<1 and d*(1-b)<=n-1
            if b*(4*n-1)>=3*n or 2*d*(1-b)<=n-b:continue
            check_cubic(b,d,n)
            count+=1
    assert count==3293
    print('PASS cubic via stationary points in quadratic fields',count,flush=True)


def beta_upper(d,n):
    def bound(p):
        z=d-2*p+1
        disc=p*z*(p*z+4*n*(d-p)*(n-p))
        return F(10**10*p*(2*n*(d-p)-z)-isqrt(10**20*disc),10**10*2*d*n*(p-1))
    return max([F(n,2*n-1)]+[bound(p)for p in range(2,min(n,d//2)+1)])


def fracvar(p):
    t=p-p.numerator//p.denominator
    return t*(1-t)


def check_target(d,n,b,x,subsets):
    eta=1-b
    u=1-b/n
    theta=eta/u
    g=lambda t:(eta-u*t)/(1-2*t)
    h=lambda t:t*g(t)
    H=sum(h(t)for t in x if t<=theta)
    X=sum(t-theta for t in x if t>theta)
    loss=[h(t) if t<=theta else -H*(t-theta)/X for t in x]
    p=[a-c for a,c in zip(x,loss)]
    assert sum(x)==sum(p)==n and min(p)>=0
    assert sum(w*w/t for w,t in zip(loss,x)if t)<=b
    for A in subsets:
        T=sum((x[i]for i in A),F(0))
        P=sum((p[i]for i in A),F(0))
        v=b*T*(1-T/n)-(P-T)**2
        assert fracvar(P)<=v<=P*(n-P),(d,n,b,A,T,P,v)
        if all(x[i]<=theta for i in A):
            assert v<=P*(len(A)-P)
            if any(x[i]==theta for i in A) and len(A)<=d:
                assert v>=theta*(1-theta)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    rng=Random(49139)
    trials=0
    for d,n in [(4,4),(4,100),(5,5),(8,4),(9,4),(11,99),(12,5),(19,7),(25,9),
                (26,9),(27,9),(35,8),(80,29),(400,100),(600,1000)]:
        b=beta_upper(d,n)
        t=(1-b)/(1-b/n)
        for j in range(1,min(d//2,n)):
            p=j+1
            D=d-2*j-1
            for v in (t/3,t/2,t):
                T=d*v
                H=T*(1-b-(1-b/n)*v)/(1-2*v)
                P=T-H
                vf=b*T*(1-T/n)-H*H
                y=(1-2*v)*(vf+(P-j)*(P-j-1))
                assert y==j*p*(1-2*v)-2*d*b*j*v*(1-2*v)+d*D*(2*b-1-b/n)*v*v
                if p<=d*b*t/(1-t):
                    assert y>=F(j,p)*(d*b*v-p*(1-v))**2
        for k in (1,2,3,d//2):
            for i in range(3):
                x=[t if (j+i)%3==0 else t*F(rng.randrange(12),12) for j in range(d+1-k)]
                w=[rng.randrange(1,100)for j in range(k)]
                excess=n-sum(x)-t*k
                x.extend(t+excess*F(h,sum(w)) for h in w)
                if d<10:
                    A=[s for j in range(1,d+1)for s in combinations(range(d+1),j)]
                else:
                    A=[[j for j in range(d+1)if rng.randrange(2)]for _ in range(12)]
                    A.append(list(range(d+1-k)))
                check_target(d,n,b,x,A)
                trials+=len(A)
    print('PASS grouped count projections on rational test subsets',trials,flush=True)


if __name__=='__main__':
    tests()
    second_guard()
