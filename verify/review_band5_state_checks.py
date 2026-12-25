"""Direct rational recomputation of state-dependent amplitudes on signed integer laws."""
from collections import Counter
from random import Random
from anchor_rational import F,sqrt
from review_band6_slope_checks import endpoints
from review_band6_partition import radius
from review_band5_state import amplitude


def verify():
    rng=Random(102221)
    counts=Counter()
    for trial in range(1800):
        T=F(rng.randrange(160,380),10)
        p0=F(rng.randrange(85,99),100)
        p=F(4,5)
        P0=p0*T
        D=F(rng.randrange(55,91),100)
        f=F(rng.randrange(52,100),100)
        H=F(rng.randrange(155,290),100)
        V=f*f+F(rng.randrange(25,101),100)
        delta=F(rng.randrange(1,31),100)
        core=F(rng.randrange(104,130),100)
        states=[]
        for sign in (1,-1):
            # ||c||=a allows an outcome with a larger amplitude than core.
            s=F(1) if sign<0 else F(rng.randrange(-85,48),100)
            scale=core+F(rng.randrange(1,31),100) if sign<0 else core
            u=sign*delta
            a=1+min(u,u/4)/p0
            c=a*s+f*(1-s*s)/P0
            assert abs(c)<=a
            m=c*scale*D/f
            assert scale==max(core,f*abs(m)/(D*a))
            states.append((u,a,s,c,m,scale))
        def avg(seq):
            return sum(seq,F(0))/len(states)
        lam=avg(H*m/D for u,a,s,c,m,scale in states)-p0/(D*T)
        if not F('.45')<=lam<=1:continue
        Ws=[(H*m/D-(p0+u)/(D*T))/lam-1 for u,a,s,c,m,scale in states]
        assert avg(Ws)==0
        counts['paired states']+=1
        q=1-delta/p
        top=max(f*abs(m)/D for u,a,s,c,m,scale in states)
        Lam=max(core,top/q)
        v=sqrt(avg(w*w for w in Ws))
        margin=lam*(1-v*delta/(p*q))-Lam*H/(p*T*q)
        counts['positive margin']+=int(margin>0)
        S=avg(scale*s for u,a,s,c,m,scale in states)
        assert S>=f*margin/H
        b2=avg(f*f*m*m/(D*D*a) for u,a,s,c,m,scale in states)
        base=avg(a for u,a,s,c,m,scale in states)
        upper=lower=F(0)
        for u,a,s,c,m,scale in states:
            X=(p0+u)*T
            r=radius(f,abs(s),V)
            d=r/T
            assert min(P0,X)>r
            def cap(l):
                return min(l/p,1+((l-p)+3*d)/(4*p))
            def vals(l):
                h=amplitude(l,cap(l),d,p,q,top,core,Lam)
                return h/l,h*h/l
            left,right=p-delta-d,1+delta+d
            knots=[left,right,p+d,p*q+d]
            tops=[max(z) for z in zip(*(vals(l) for l in knots))]
            for high in (False,True):
                tau=s if high else c/a
                nu=V-f*f*(1-s*s) if high else V
                moment=[F(0)]*5
                for j in (-1,1):
                    shift=f*(j-s) if high else 0
                    for k,mass in endpoints(X,X+shift,nu,r):
                        prob=mass*(1+j*tau)/2
                        l=k/T
                        A=a+(k-X)/P0
                        assert left<=l<=right and A>0
                        h=amplitude(l,cap(l),d,p,q,top,core,Lam)
                        assert scale*A<=h*Lam and h<=cap(l)
                        assert all(x<=z for x,z in zip(vals(l),tops))
                        counts['rational atoms']+=1
                        counts['strict improvement']+=int(h<cap(l))
                        for i,w in enumerate((1,k-X,(k-X)**2,scale*A*j/f,
                                              scale*A*j*(k-X)/f)):
                            moment[i]+=prob*w
                assert moment[:4]==[1,0,V,m/D]
                if high:
                    assert moment[4]==scale*(a-c*c/a+(f*(1-s*s)/P0)**2/a+V*s/(f*P0))
                    upper+=moment[4]/2
                else:
                    assert moment[4]==V*m/(P0*D*a)
                    lower+=moment[4]/2
        assert upper>=core*base-b2/core+V*margin/(P0*H)
        assert lower==V/P0*avg(m/(D*a) for u,a,s,c,m,scale in states)
    assert counts['paired states']>=300 and min(counts.values())>0
    print('PASS variable amplitude, signed conditional moments and two envelope maxima',dict(counts))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
