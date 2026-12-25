"""Check the signed peeling inequalities starting with unscaled low labels."""
from random import Random
from collections import Counter
from anchor_rational import F
from review_band5_signed import shift_bound,moments


def verify(extra=None,individual=None):
    rng=Random(53201)
    counts=Counter()
    for trial in range(720):
        d=rng.randrange(24,65)
        kappa=F(rng.randrange(45,65),100)
        eta=F(rng.randrange(17,24),100)
        n=F(rng.randrange(18,25))
        def gram(t):return eta-kappa*t/(1-2*t)
        tags=tuple(F(rng.randrange(4,24),100) for _ in range(d-rng.randrange(3)))
        T=sum(tags)
        H=sum(t*gram(t) for t in tags)
        Hs=T*gram(T/d)
        if not 0<H<Hs or T>=n:continue
        U=H*H/(T*(1-T/n))
        G=H/T
        a=H*(eta-G)/U
        Q=H*(Hs-H)
        q=Q/T
        D=Hs*Hs-H*H
        assert D==2*Q+(Q/H)**2
        assert 0<q<a*U
        Y=tuple(H*(G-gram(t)) for t in tags)
        w=tuple(t/U for t in tags)
        assert sum(t*y for t,y in zip(tags,Y))==0
        assert sum(t*(y+q)**2/(a*U+y) for t,y in zip(tags,Y))<=Q
        size=rng.randrange(1,len(tags)//2)
        I=set(sorted(range(len(tags)),key=lambda j:abs(Y[j]),reverse=True)[:size])
        J=set(range(len(tags)))-I
        for _ in range(6):
            s=sum(tags[i]*Y[i] for i in I)/sum(tags[j] for j in J)
            cap=min(abs(Y[i]+s) for i in I)
            floor=max(abs(Y[i]+s) for i in J)
            if 0<floor<=cap:break
            I=set(sorted(range(len(tags)),key=lambda j:abs(Y[j]+s),reverse=True)[:size])
            J=set(range(len(tags)))-I
        else:continue
        sign=1 if s>0 else -1 if s<0 else 0
        counts['profiles']+=1
        counts['positive' if sign>0 else 'negative' if sign<0 else 'zero']+=1
        counts['labels']+=len(tags)
        m=sum(w[i] for i in I)
        nu=sum(w[i] for i in I if Y[i]+s<0)
        c=(floor+cap)/2
        B=D+F(rng.randrange(1,9),100)
        yB=sum(w[i]*Y[i]**2 for i in I)+sum(w[i]*s*s for i in J)
        zB=sum(w[i]*(Y[i]+s)**2 for i in J)
        assert sum(w[i]*(Y[i]+s) for i in I)==T*s/U
        assert sum(w[i]*(Y[i]+s)**2 for i in I)==yB+T*s*s/U
        C1=sum(w[i]*gram(tags[i]) for i in I)
        C2=sum(w[i]*gram(tags[i])**2 for i in I)
        ell=min(gram(t) for t in tags)
        top=eta
        Z=(C1-ell*m)/(top-ell)
        for eps in (F(0),F(1,50)):
            x,X=1-eps,1+eps
            A=X*a
            K=A+max(Y)/U
            l,h=s-c*eps,s+c*eps
            assert sum(t*(y+s)**2/(A*U+y) for t,y in zip(tags,Y))<=Q+T*(s-q)**2/(A*U-q)
            pair=shift_bound(x*T,X*T,x*U,X*U,x*m,X*m,x*c,X*c,x*yB,X*yB,
                             x*B,1+zB/B,X*m,A,K,Q*X,l,h)
            assert pair is not None and pair[0]>=nu and pair[1]>=zB/B
            bounds=moments(x*T,X*T,x*U,X*U,x*H,X*H,x*G,X*G,x*m,X*m,X*yB,l,h,ell,top)
            assert abs(C1)<=bounds[0] and C2<=bounds[1] and bounds[2]<=Z<=bounds[3]
            if extra is not None:
                extra(T,U,H,G,m,c,yB,l,h,nu,x,X,C1,C2,s)
            if individual is not None:
                individual(T,U,H,kappa,a,A,Q,x,X,l,h,c,tags,I,J,Y,s)
            counts['intervals']+=1
    assert counts['positive'] and counts['negative'] and counts['profiles']>=300
    print('PASS signed reciprocal, negative mass, absolute regression and axis bounds',dict(counts))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
