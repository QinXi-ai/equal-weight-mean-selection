"""Exact checks of the four-layer identities, independent of the box code."""
from collections import Counter
from csv import reader
from fractions import Fraction as Q
from itertools import product
from math import floor
import sys


def mean(weights,values):
    return sum(w*x for w,x in zip(weights,values))


def audit(d,n,t,shift,stats):
    b=Q(d+1-n,d)
    eta=1-b
    beta=b/n
    kappa=2*b-1-beta
    assert 0<kappa and 0<shift<t
    # Five distinct target values, compressed by multiplicity.
    m=[1,1,d-4,1,1]
    x=[t-shift,t-shift/4,t,t+shift/4,t+shift]
    g=lambda z:(eta-(1-beta)*z)/(1-2*z)
    T=mean(m,x)
    assert T==d*t<n
    X=[z/T for z in x]
    law=[a*z for a,z in zip(m,X)]
    H=sum(a*z*g(z) for a,z in zip(m,x))
    assert H>0 and g(max(x))>=-H/(n-T)
    G=H/T
    p=[z*(1-g(z)) for z in x]
    delta=[G-g(z) for z in x]
    Jset=list(product(range(5),repeat=2))
    # Ordered pairs, with the diagonal member of each class deleted.
    def rows(W):
        return [sum((m[j]-(i==j))*W[i,j] for j in range(5)) for i in range(5)]
    W={(i,j):p[i]*p[j]-x[i]*x[j]*(beta+g(x[i])*g(x[j])) for i,j in Jset}
    P=mean(m,p)
    J=mean(m,rows(W))
    V=J+P-P*P
    assert P==T-H and V==b*T*(1-T/n)-H*H
    D=H-b*(1-T/n)
    assert D>0 and J==P*(T-1)-T*D
    assert all(u==z*(J/T+(T-1)*v) for u,z,v in zip(rows(W),x,delta))
    loss=T*g(t)-H
    tangent=[kappa*(z-t)**2/((1-2*t)**2*(1-2*z)) for z in x]
    assert loss==mean(m,tangent)
    Xi=sum(a*z*v*v for a,z,v in zip(m,x,delta))
    assert Xi==mean(m,[(eta-g(z))*l for z,l in zip(x,tangent)])-loss*loss/T
    assert Xi<=(eta-g(x[-1]))*loss-(g(x[0])-g(x[-1]))*tangent[0]-loss**2/T
    true_dev=mean(m,[(z-t)**2 for z in x])
    assert true_dev<=loss*(1-2*t)**2*(1-2*x[0])/kappa
    dots=[1/(1-2*z) for z in X]
    c=mean(law,[z*v for z,v in zip(dots,delta)])/(1+mean(law,dots))
    f=[z*(v-c) for z,v in zip(dots,delta)]
    assert mean(law,f)==c and 0<=c<=Xi/(T*T*kappa*(1-2*X[-1])**2)
    # The larger near-integer count means need a stronger tilt to keep
    # the residual zero atom nonnegative.
    a,u=(Q(7),Q(5)) if n>=30 else (Q(5),Q(3))
    marginal=[Q(0)]*5
    second={ij:Q(0) for ij in Jset}
    total=ks=fs=ls=ts=Q(0)
    score=Q(0)
    for lam,weight,first in ((-a,(u*P+D)/(a+u),u*J/(a+u)),
                              (u,(a*P-D)/(a+u),a*J/(a+u))):
        assert weight>0
        avg=1+first/weight
        j=floor(avg)
        assert 2<=j<n and j+1<d
        residual=V+(P-j)*(P-j-1)
        A=kappa+((2*j+1)*(1+beta)-2*b)/d
        C=j*(b+Q(j+1,d))
        assert residual==((A*T-2*C)*T+j*(j+1))/(1-2*t)+(2*T-2*j-1)*loss
        factor=u if lam<0 else a
        score+=(factor*residual/(j*(j+1))+(1 if lam>0 else -1)*2*D/(j+1))
        # Construct the raw perturbed edges first, then derive the normalized r.
        R={(i,h):W[i,h]+lam*x[i]*x[h]*(f[i]+f[h]) for i,h in Jset}
        assert mean(m,rows(R))==J
        for z,v,r0,r1 in zip(x,delta,rows(W),rows(R)):
            assert r1-r0==lam*T*z*v
        scale=1-beta-2*G+2*lam*c
        r=[(v+lam*(z-c))/scale for v,z in zip(delta,f)]
        assert scale>0 and mean(law,r)==0 and min(r)>-Q(1,2)
        edge={(i,h):X[i]*X[h]*(1+r[i]+r[h]) for i,h in Jset}
        assert all(R[h]==T*T*scale*edge[h] for h in Jset)
        e2=mean(law,[z*z for z in r])
        gain=max(abs(1+lam),abs(1+lam/(1-2*X[-1])))
        assert e2<=gain*gain*Xi/(T*scale*scale)
        for k,linear in ((j,1+j-avg),(j+1,avg-j)):
            prob=weight*linear/k
            assert prob>=0
            total+=prob
            ks+=prob*k
            fs+=prob*k*(k-1)
            ls+=prob*k*lam
            ts+=prob*k*(k-1)*lam
            L=mean(m,rows(edge))
            row=rows(edge)
            pp=[k*t/L for t in row]
            rho=[k*z*(1+2*w)/(1+w) for z,w in zip(X,r)]
            Bd=k*mean(law,[z*(1+2*w) for z,w in zip(X,r)])
            assert L==1-Bd/k
            assert (Bd/k-Q(1,d)-true_dev/T**2)**2<=4*x[-1]*true_dev*e2/T**3
            assert all(px==z*(1+w)*(k-o)/L for px,z,w,o in zip(pp,X,r,rho))
            ds=[1-k*z+(1-2*k*z)*w for z,w in zip(X,r)]
            diagonal=[k*z*(1+w)*(1-o)/L for z,w,o in zip(X,r,rho)]
            assert all(0<z<=Q(1,2) for z in diagonal)
            assert all(0<z<1 for z in pp)
            alpha=1-k*X[-1]
            gamma=1-2*k*X[-1]
            first_E=(k-1)*mean(law,[w*w/v for w,v in zip(r,ds)])
            Rlo=-min(r)
            hermite=(k-1)*alpha*e2/((alpha-gamma*Rlo)*(alpha+gamma*e2/Rlo))
            assert first_E<=hermite<1
            for i in range(5):
                marginal[i]+=prob*pp[i]
            for h in Jset:
                second[h]+=prob*k*(k-1)*edge[h]/L
            stats['layers']+=1
            stats['ordered_pairs']+=d*(d-1)
    assert (ks,fs,ls,ts)==(P,J,-D,0)
    assert (a+u)*(1-total)==score and 0<=total<=1
    assert p==marginal and W==second
    stats['profiles']+=1
    stats['labels']+=d


def main(paths):
    stats=Counter()
    seen=set()
    for path in paths:
        with open(path,encoding='ascii') as f:
            rows=reader(f)
            assert next(rows)==['d','n','h']
            for row in rows:
                d,n,h=map(int,row)
                assert h==0 and (d,n) not in seen
                seen.add((d,n))
                for frac,shift in ((Q(3,5),Q(1,100)),(Q(13,20),Q(3,100)),
                                   (Q(7,10),Q(1,25))):
                    audit(d,n,n*frac/d,shift,stats)
    print('PASS four-layer identities, cells',len(seen),dict(stats))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    main(sys.argv[1:] or ['universal_geom_four1.csv'])
