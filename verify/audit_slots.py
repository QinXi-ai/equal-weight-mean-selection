"""Independent exact checks of high-label templates and real-capacity rounding.

No discovery imports. The full coverage replay is in slots.run. Here we test
the coefficient reduction at arbitrary high weights directly against the raw
matrix, including the correction at virtual low knots.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb,isqrt
from random import Random
import gzip,json
import high_slots as hs
import slots
from certificate import path
from sparse_replay import fields
from audit_graded import corners


def phi(x):
    u=x-int(x)
    return u*(1-u)


def capacity():
    checks=failures=0
    for J in range(3,85):
        def test(W):
            return 4*(J-2)*W*(W-J-1)-J*(J-3)**2
        assert test(2*J-2)>=0
        for W in {F(J),F(J+1),F(2*J-2),F(7*J,6),F(5*J,4),F(4*J,3),F(3*J,2)}:
            t=F(1,2)+(W-1)/(J-1)
            c=J*(J-1)/W/(W-1)
            f=lambda v:c*v*(v-1)-2*J*v/W+2
            assert W-t>=W/2 and t>=F(3,2)
            assert 4*W*(W-1)*(J-1)*f(t)==test(W)
            if test(W)<0:
                assert f(t)<0
                failures+=1
                continue
            T=J*(W-J)/(W-1)
            assert 1<=T<=J
            for i in range(24):
                v=1+(W-2)*i/23
                u=J*v/W
                var=T*(v/W)*(1-v/W)
                assert f(v)-f(t)==c*(v-t)**2
                assert var+u*(u-1)==c*v*(v-1)
                assert var>=phi(u)
                checks+=1
    return checks,failures


def coef(H,R,t):
    a,C,Q=t
    beta=R-H*a
    L=(R-1)*a-(H-1)*C
    S=(R-1)*beta-(H-2)*L-Q
    return beta,L,S


def templates():
    tests=labels=0
    for H in range(2,12):
        for R in range(12):
            for t in hs.templates(H,R):
                a,C,Q=t
                raw=[z for v in t for z in (v.numerator,v.denominator)]
                assert slots.legal(H,R,*raw)==t
                beta,L,S=coef(H,R,t)
                assert S>=0 and a+beta>=0
                if Q==0:
                    # The vertex has H-1 binary coordinates.
                    j=(H-1)*a
                    assert 0<=j<=min(H-1,R)
                    assert (H-1)*(H-2)*C+j>=j*j
                    assert C+L>=0
                elif beta>0 and Q>beta*(beta-1) and not (H==2 and a==F(1,2) and S==0):
                    l=beta/(beta*beta-Q)
                    D=l*beta
                    assert l.denominator==D.denominator==1 and l>=2
                    y=H*a*(1-a)/(H-1)
                    assert a>=y and H*y>=1
                    for i in range(int(D)+1):
                        u=a+i/l
                        assert phi(u)<=y*(1-F(1,H))
                        labels+=1
                for r in (F(0),F(1,7),F(1,2),F(2,3),F(1)):
                    m=a+beta*r
                    U=S*r+Q*r*r
                    assert 0<=m<=R and U<=m*(R-1) and U+m-m*m>=phi(m)
                    # All other weights may be concentrated or uniform.
                    for w in (1-r,(1-r)/(H-1)):
                        if H==2:assert w==1-r
                        assert C+L*(r+w)+Q*r*w>=0
                tests+=1
    return tests,labels


def raw_check(n,b,H,v,record,w):
    pts,k=slots.profile(v)
    den,*items=record
    g=len(k)
    size=g+H
    out=[[0]*size for _ in range(size)]
    means=[0]*size
    def put(i,j,t):out[i][j]+=t
    assert sum(w)==1 and min(w)>=0 and sum(item[-1]for item in items)==den
    for item in items:
        *r,a0,a1,c0,c1,q0,q1,mass=item
        a,C,Q=F(a0,a1),F(c0,c1),F(q0,q1)
        R=n-sum(r)
        beta,L,S=coef(H,R,(a,C,Q))
        p=r+[a+beta*x for x in w]
        assert sum(p)==n
        for i,u in enumerate(p):
            means[i]+=mass*u
            for j,t in enumerate(p):
                if j<g or i<g:z=u*t
                elif i==j:z=u+S*w[i-g]+Q*w[i-g]**2
                else:z=C+L*(w[i-g]+w[j-g])+Q*w[i-g]*w[j-g]
                put(i,j,mass*z)
    # Construct the aggregated raw target from the original definition.
    alpha=1+b/n
    theta=(1-b)/(1-b/n)
    eta=1-b
    K=2*b-alpha
    low=[(t,z*K)for t,z in pts]
    x=[h*t for h,(t,z)in zip(k,low)]
    z=[h*q for h,(t,q)in zip(k,low)]
    X=n-sum(x)-H*theta
    Y=n-b-sum(z)-H*eta
    x.extend(theta+X*v for v in w)
    z.extend(eta+Y*v for v in w)
    assert sum(x)==n and sum(z)==n-b
    for i in range(size):
        assert 2*means[i]==den*(alpha*x[i]+z[i])
        assert sum(out[i])==n*means[i]
        for j in range(size):
            y=b*x[i]*(i==j)+(x[i]*z[j]+x[j]*z[i])/2
            for h,(t,l)in enumerate(low):
                d=k[h]*(t*l+(K*t-l)/2)
                vi=F(i==h) if i<g else -w[i-g]
                vj=F(j==h) if j<g else -w[j-g]
                y-=d*vi*vj
            assert y*den==out[i][j]
    return size**2


def records(n,d,seed=634):
    rng=Random(seed)
    key,a,u,b,g=slots.group(n,d)
    cells=patterns=0
    with gzip.open(path(key),'rb')as f:
        for H in range(u,a-1,-1):
            from itertools import combinations_with_replacement as multi
            from certificate import required
            knots=corners(g)[1:-1]
            prof=list(multi(knots,d+1-H))
            assert len(prof)==comb(d+1-H+len(knots)-1,d+1-H)
            take={0,len(prof)-1,rng.randrange(len(prof))}
            for i,v in enumerate(prof):
                rec=json.loads(f.readline())
                if type(rec)==int:
                    for _ in range(1+sum(1 for _ in required(H,rec))):assert f.readline()
                elif i in take:
                    w=[rng.randint(0,11)for _ in range(H)]
                    w[0]+=1
                    cells+=raw_check(n,b,H,v,rec,[F(t,sum(w))for t in w])
                    patterns+=1
        assert not f.read()
    print('PASS full raw matrix',key,patterns,'sampled profiles',cells,'entries',flush=True)


def tests():
    print('PASS real capacities and two-label obstructions',*capacity(),flush=True)
    print('PASS conditional triples and fractional scalar checks',*templates(),flush=True)


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Run without -O')
    tests()
    for s in sys.argv[1:]:records(*map(int,s.split('/')))
