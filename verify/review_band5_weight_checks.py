"""Direct verification from exact label masses through normalized edge weights."""
from collections import Counter
from random import Random
from anchor_rational import F,sqrt
import review_band5_weight as program


def verify(extra=None,both=None):
    rng=Random(760927)
    stats=Counter()
    g=program.g
    for _ in range(480):
        n=rng.randrange(45,106)
        b=F(rng.randrange(765,841),1000)
        beta=b/rng.randrange(30,57)
        eta=1-b
        kap=2*b-1-beta
        t=[F(rng.randrange(7,22),100) for j in range(n)]
        G=[eta-kap*v/(1-2*v) for v in t]
        T=sum(t)
        x=[a/T for a in t]
        G0=sum(a*h for a,h in zip(x,G))
        H=F(rng.randrange(165,294),100)
        D=1-beta-2*G0
        f=F(rng.randrange(55,111),100)
        k=F(rng.randrange(5,int(1+T)))
        high=k/T
        X=k*max(x)
        u=[H*(G0-v)/f for v in G]
        assert sum(a*v for a,v in zip(x,u))==0
        z=sum(a*v*v for a,v in zip(t,u))
        Zbar=sum(a*v/(1-2*a) for a,v in zip(x,u))/(1+sum(a/(1-2*a) for a in x))
        Z=[(v-Zbar)/(1-2*a) for a,v in zip(x,u)]
        assert sum(a*v for a,v in zip(x,Z))==Zbar>=0
        o=max(x)
        assert Zbar<=min(o*sqrt(z/T)/(2*(1-2*o)),f*z/(T*T*H*kap*(1-2*o)**2))
        g.cut=max(map(abs,u))
        g.fall=F(0)
        g.Utop,g.U,g.tup,g.H,g.kap=F(1),F(1),T,H,kap
        L=F(rng.randrange(62,148),100)
        M=f/(D*H)
        R,E,cold=program.bounds(L,L*sqrt(high),M,f,high,T,o,z,F(1),F(0),F(5),F(100),F(0))
        if cold is None or R>=F(1,2):continue
        delta,lin,v,K=cold
        assert K==k
        if R<=delta:continue
        X0,neg,pos=program.envelopes(R,X,high,eta-G0,kap,delta,lin,v*f/H)
        stats['profiles']+=1
        for sign in (-1,1):
            w=[sign*L*q+M*(h-q) for q,h in zip(Z,u)]
            mean=sum(a*v for a,v in zip(x,w))
            assert mean==(sign*L-M)*Zbar and 1+2*mean>0
            r=[(q-mean)/(1+2*mean) for q in w]
            assert sum(a*v for a,v in zip(x,r))==0
            assert max(map(abs,r))<=R
            assert (k-1)*sum(a*v*v for a,v in zip(x,r))<=E
            if both is not None:
                both(sign,eta-G0,kap,f/H,z,u,x,r,k,R,cold)
            Zedge=[v/(1-k*a+(1-2*k*a)*v) for a,v in zip(x,r)]
            energy=(k-1)*sum(a*v*q for a,v,q in zip(x,r,Zedge))
            if sign<0:
                assert max(Zedge)<=pos
                rho=max(k*a*(1+2*v)/(1+v) for a,v in zip(x,r))
                assert rho<=max(X*(1+2*delta)/(1+delta),X0*(1+2*R)/(1+R))
            else:
                if extra is not None:
                    extra(L,M,f,high,T,o,z,k,u,x,r)
                assert -min(Zedge)<=neg
                mn=1-X0-(1-2*X0)*R
                B=(1-X-(1-2*X)*delta-mn)/(R-delta)
                A=mn+B*R
                if B>0:
                    assert all(A+B*v<=1-k*a+(1-2*k*a)*v for a,v in zip(x,r))
                    assert energy<=E*A/(mn*(A+B*E/((K-1)*R)))
                    stats['affine energy']+=1
            stats['signs']+=1
            stats['coordinates']+=n
    assert stats['profiles']>100 and stats['affine energy']>50
    print('PASS weighted means, projected energy, signed coordinates and affine denominator',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
