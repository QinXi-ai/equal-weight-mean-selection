"""Independent checks of the analytic identities and all small-cell moments.

The standalone integer-table verifier remains universal_base3_verify.py.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as multi
from math import comb
import universal_base3_verify as test
from universal import target
from universal_baseline_coefficients import aggregate

O=F(1)


def small():
    terms=rows=0
    for d in range(3,10):
        for tag,b,prof,r in test.profiles(d):
            mu,U=test.polar(b,prof,r)
            vector=mu+[a for row in U for a in row]
            groups=aggregate(prof,r,vector)
            assert groups==target(prof,r,b,3)[1]
            terms+=1
            rows+=len(groups)
    print('PASS independent expansion of all polarized targets',terms,'rows',rows,flush=True)


def pairs():
    cases=0
    for m in range(2,19):
        b=max(F(2,3),F(m-2,m-1))
        k=F(3,2)*b-1
        for j in range(5):
            a=[1+((i**2+3*i+j)%11 if j else 0) for i in range(m)]
            x=[F(2*v,sum(a)) for v in a]
            if max(x)>=F(1,2):
                z=[F(0)]*m
                z[x.index(max(x))]=2-b
            else:
                caps=[k*t/(1-2*t) for t in x]
                assert sum(caps)>=2-b
                z=[(2-b)*v/sum(caps) for v in caps]
            def pair(i,h):
                return (x[i]*z[h]+x[h]*z[i]+(i==h)*(k*x[i]-z[i]))/4
            prob=[[pair(i,h) for h in range(m)] for i in range(m)]
            assert sum(map(sum,prob))==1 and min(map(min,prob))>=0
            means=[2*sum(row) for row in prob]
            for i in range(m):
                for h in range(m):
                    u=2*prob[i][h]+(i==h)*means[i]
                    v=u-means[i]*x[h]-means[h]*x[i]+x[i]*x[h]
                    assert v==b*((i==h)*x[i]-x[i]*x[h]/2)
            cases+=1
    print('PASS n=2 complete pair matrices',cases,flush=True)


def triples():
    cases=0
    cross=0
    for m in [*range(11,42),50,100,1000]:
        c=F(6,m*(m-1))
        A=F(1,4)-F(9,4*(m-3)**2)
        L=F(m-2,2*(m-3))
        D2=F(6*(m-2),(m-4)*(m-3)**2)
        assert F(1,(m-3)**2)<D2<=F(9,(m-3)**2)<=(1-L)**2
        assert (L*L-D2/3)*F(m-4,m-2)==A
        assert F(m,6*(m-2))<=A
        for s in range(1,m+1):
            cases+=1
            mean=lower=upper=F(0)
            for v in range(4):
                p=F(comb(s,v)*comb(m-s,3-v),comb(m,3))
                if not p:continue
                a=v*(1+L*(s-v))/s
                mean+=p*a
                upper+=p*(v-1)*a*int(v<s)
                # For v=2 use D<=3/(m-3); this dominates the
                # positive-part expectation of the exact affine noise.
                if v==2:
                    lower+=p*sum(2*max(F(0),a-1+F(3*z*(s-v),s*(m-3)))
                                 for z in (-1,0,1))/3
                if v==3:
                    assert 1<=a<2
                    lower+=2*p*(a-1)
            assert mean==F(3,m)*(1+F((m-2)*(s-1),2*(m-1)))
            assert lower<=c*A*(s-1)*(s-2)<=upper
        for a in range(1,min(12,m)):
            for h in range(1,min(m-a,11)+1):
                mixed=F(0)
                # Average over the joint hypergeometric occupancy directly.
                for v,w in ((1,1),(1,2),(2,1)):
                    p=F(comb(a,v)*comb(h,w)*comb(m-a-h,3-v-w),comb(m,3))
                    mixed+=p*F(v*w,a*h)*((1+L*(a-v))*(1+L*(h-w))-D2*(a-v)*(h-w)/3)
                assert mixed==c*(1+F(a+h-2,2)+A*(a-1)*(h-1))
                cross+=1
        b=F(m-3,m-1)
        t=F(3,2*(m-3))
        for k in (0,1,2,5,8):
            if k+2>m:continue
            weights=(F(2,7),F(5,7))+(F(0),)*(m-k-2)
            # The aggregate high target is quadratic in k. Evaluate
            # directly using theta, kappa*t and the correction in (1).
            theta=F(3,m)
            K=2*b-1-b/3
            X=k*(theta-t)
            Y=k*(1-b-K*t)
            x=[theta+X*w for w in weights[:2]]
            z=[1-b+Y*w for w in weights[:2]]
            U=x[0]*z[1]/2+x[1]*z[0]/2-k*K*t*t*weights[0]*weights[1]
            assert U==c*(1+F(k,2)+A*k*(k-1)*weights[0]*weights[1])
            for i in (0,1):
                mean=((1+b/3)*x[i]+z[i])/2
                f=b*x[i]+x[i]*z[i]-k*K*t*t*weights[i]**2-mean
                assert f==c*A*k*(k-1)*weights[i]**2
                assert mean==theta*(1+F(m-2,2*(m-1))*k*weights[i])
    print('PASS analytic n=3 group tests',cases,'cross tests',cross,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    pairs()
    triples()
    small()
