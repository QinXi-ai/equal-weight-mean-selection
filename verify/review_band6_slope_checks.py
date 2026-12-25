"""Recompute the two covariances and both signed integer laws as rational examples."""
from collections import Counter
from random import Random
from math import floor,ceil
from anchor_rational import F,sqrt
import review_band6_slope as layer
from review_band6_partition import radius


def profiles(rng,counts):
    g=layer.g
    for _ in range(2500):
        n=F(rng.randrange(44,66))
        T=n*F(rng.randrange(48,74),100)
        b=F(rng.randrange(78,87),100)
        H=F(rng.randrange(225,346),100)
        beta=b/n
        chi=1-T/n
        U=H*H/(T*chi)
        if U>=b or 2*U<b:continue
        V=(b-U)*T*chi
        G=H/T
        group=[(F(rng.randrange(1,21),25),F(rng.randrange(-20,184),1000))
               for _ in range(rng.randrange(3,22))]
        M=sum(t for t,x in group)
        P=T-U*M
        if P<4:continue
        C=sum(t*x for t,x in group)
        e=sum(t*x*x for t,x in group)
        S=H*(M*G-C)
        G0=(H-U*C)/P
        yb=H*H*sum(t*(x-G)**2 for t,x in group)+U*S*S/P
        if yb>V:continue
        assert e==M*G**2-2*G*S/H+(yb-U*S*S/P)/H**2
        u=U/b
        a,d,c=1-beta*u*M,1-u*e,u*C
        det=a*d-beta*c*c
        assert min(a,d,det)>0
        ss0=b*U*M-beta*(U*M)**2-(U*C)**2
        ss1=b*U*C-beta*U*U*M*C-U*U*C*e
        ss2=b*U*e-beta*U*U*C*C-U*U*e*e
        def cov(v,w):
            x,y=v
            z,t=w
            return (x*z*ss0+(x*t+y*z)*ss1+y*t*ss2)/(b*det)**2
        Q=d,c
        W=beta*c,a
        R=tuple(beta*(n-T)*x-H*y for x,y in zip(Q,W))
        D=tuple(-beta*x-G0*y for x,y in zip(Q,W))
        assert beta*cov(Q,Q)==d/det-1 and cov(W,W)==a/det-1
        assert cov(Q,W)==c/det
        assert -cov(R,W)*det/H==a*u*e+beta*c*c-G*C
        assert cov(R,R)<=V
        counts['profiles']+=1
        top=max(abs(x) for t,x in group)
        g.g=top
        g.newT,g.newG,g.Gmin=T,G,G
        g.U,g.Utop,g.H=U,U,H
        g.b,g.down_top,g.beta,g.sig=b,b,beta,H/(n-T)
        if 1-beta*M-top*top*M<=0:continue
        v0=sqrt(top*top*M/(1-beta*M-top*top*M))
        rr=sqrt(cov(R,R))
        v,dev,cross=layer.moments(M,M,M,top,top,yb,G0,G0,rr,v0,V,P)
        assert v*v>=cov(W,W) and dev*dev>=cov(D,D)
        assert cross>=-cov(R,W)/H
        counts['moment bounds']+=1
        counts['cross improved']+=int(cross<rr*v/H)
        counts['variance improved']+=int(v<v0)


def endpoints(center,mean,var,r):
    a,b=F(ceil(center-r)),F(floor(center+r))
    l,h=F(floor(mean)),F(floor(mean)+1)
    assert a<=l<=mean<=h<=b or a<=l==mean<=b
    lo=(mean-l)*(h-mean)
    hi=(mean-a)*(b-mean)
    assert lo<=var<=hi and a<b
    mix=(var-lo)/(hi-lo) if lo<hi else F(0)
    for x,y,p in ((a,b,mix),(l,h,1-mix)):
        for k,z in ((x,p*(y-mean)/(y-x)),(y,p*(mean-x)/(y-x))):
            if z:
                assert z>0 and abs(k-center)<=r
                yield k,z


def integers(rng,counts):
    for _ in range(2600):
        t0=F(rng.randrange(140,361),10)
        p0=F(rng.randrange(82,100),100)
        p=F(4,5)
        delta=F(rng.randrange(-40,42),100)
        Px=(p0+delta)*t0
        P0=p0*t0
        f=F(rng.randrange(20,116),100)
        V=f*f+F(rng.randrange(25,131),100)
        s=F(rng.randrange(-100,101),100)
        a=1+min(delta,delta/4)/p0
        c=a*s+f*(1-s*s)/P0
        if abs(c)>a:continue
        r=radius(f,abs(s),V)
        assert r<P0 and Px>r
        counts['integer laws']+=1
        counts['half grid used']+=int(2*r==floor(2*r))
        for high in (False,True):
            tau=s if high else c/a
            nu=V-f*f*(1-s*s) if high else V
            total=[F(0)]*6
            for j in (1,-1):
                shift=f*(j-s) if high else 0
                for k,w in endpoints(Px,Px+shift,nu,r):
                    D=k-Px
                    A=a+D/P0
                    l=k/t0
                    assert 0<A<=min(l/p,1+((l-p)/4+3*r/(4*t0))/p)
                    for i,z in enumerate((F(1),D,D*D,A*j,D*D*j,D*A*j/f)):
                        total[i]+=w*(1+j*tau)*z/2
                    counts['rational atoms']+=1
            assert total[:4]==[1,0,V,c]
            if high:
                assert total[4]==s*(V-2*f*f*(1-s*s))
                assert total[5]==a-c*c/a+(f*(1-s*s)/P0)**2/a+V*s/(f*P0)
            else:
                assert total[4]==V*c/a and total[5]==V*c/(a*f*P0)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    rng=Random(921934)
    counts=Counter()
    profiles(rng,counts)
    integers(rng,counts)
    assert min(counts.values())>0
    print('PASS regression and unit slope arithmetic',dict(counts))
