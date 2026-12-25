"""Direct tests of the two Jensen conditions for the exceptional mean."""
from collections import Counter
from itertools import product
from anchor_rational import F,lo,hi
from review_band7_axis import g,mean_cap


def check():
    stats=Counter()
    for r,n,b0,spread in product((7,8),range(59,93,4),(824,830,836,842),(9,13,17)):
        r,n,b=F(r),F(n),F(b0,1000)
        d=int(r**3)
        z=r*r/n
        if z>F('.823'):continue
        eta=1-b
        kap=2*b-1-b/n
        def val(t):return eta-kap*t/(1-2*t)
        tx=sorted(F(88+((u*11+3)%spread)*2,1000) for u in range(d))
        T=sum(tx)
        if T>=n:continue
        C=T*(1-T/n)
        H=sum(t*val(t) for t in tx)
        He=T*val(T/d)
        V=b*C-H*H
        B=V-F(1,4)
        if b*C-He*He<F(1,4) or B<=0:continue
        U=H*H/C
        G=H/T
        Y=[H*(G-val(t)) for t in tx]
        a=H*(eta-G)/U
        q=H*(He-H)/T
        assert 0<q/U<a and 2*T*q<=B
        S=(a+max(Y)/U)/(1+a)
        assert 0<S<1 and 4*a*(1+a)<=r*r*eta**2/(U*z)
        K=(1+a)*S
        def charge(i):
            return tx[i]/U*(Y[i]+q)**2/(a+Y[i]/U)
        assert sum(map(charge,range(d)))<=B/2
        excess=sum(charge(i)*(K-a-Y[i]/U) for i in range(d))
        g.chiN=(r,r)
        g.tup,g.T=hi(T),lo(T)
        g.stx=lo(z)
        g.U,g.Utop=lo(U),hi(U)
        g.etaR,g.etap=hi(r*eta),hi(eta)
        g.H,g.newG=lo(H),hi(G)
        g.ChiHi=hi(1-T/n)
        g.Scap=hi(S)
        stats['profiles']+=1
        for ix in [range(d//8),range(d//2),range(d//3,d),range(0,d,3),range(1,d-3,2)]:
            m=sum(tx[i] for i in ix)/U
            mean=sum(tx[i]*val(tx[i]) for i in ix)/(m*U)
            shift=sum(tx[i]*Y[i] for i in ix)/(T-U*m)
            y=(sum(tx[i]*Y[i]**2 for i in ix)+(T-U*m)*shift**2)/(U*B)
            assert excess<=B*(K/2-y)
            den=H*(eta-mean)/U
            c=m*max(0,H*(mean-G)-q)**2
            assert den>0 and 2*c<=B*den and c*(K-den)<=B*(K/2-y)*den
            cap=mean_cap(hi(B),lo(y),lo(m))
            assert mean<=cap<=eta
            stats['sets']+=1
            stats['strict']+=int(cap<eta)
    assert stats['profiles'] and stats['strict']
    print('PASS exceptional-mean test',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    check()
