"""Independent rational checks for the refinements in Sections 27 and 28.

This does not import any search code. The interval verifier in
universal_geom_rotate.py proves coverage of continuous profiles.
"""
from collections import Counter
from fractions import Fraction as Q


def envelope(n,b,g,theta,stats):
    # A legal row of the original water test. Choose M by inverting g.
    J=1-1/(2*b*n-1)**2
    a=1/(b*J)
    j=2*(1-b)*a
    c=(1-b)**2*a-b
    assert a>0 and c<0
    for h in range(1,26):
        cap=Q(h,64)
        M=(1-b+cap)/(1-b/n+2*cap)
        assert theta<M<Q(1,2) and -g(M)==cap
        threshold=-(a*cap**2+j*cap+c)/(n*cap)
        if threshold<=0:
            continue
        t=Q() if threshold>=1-b else (1-b-threshold)/(1-b/n-2*threshold)
        assert Q()<=t<theta and g(t)<=threshold
        for i in range(21):
            u=cap*i/20
            assert n*u*g(t)+a*u**2+j*u+c<=0
            stats['cap samples']+=1


def quartic(d,n,b,T,loss,cap,e,corr,stats):
    # Form the scaled slack twice: once from the unscaled energy,
    # once directly by (87). Test quartic degree by finite differences.
    Hc=Q(4,3)+Q(19,2)/(n*b)
    p=Q(5,4)
    C=Q(5)
    def diff(T):
        t=T/d
        A=1-b-(1-b/n)*t
        B=1-2*t
        R=n-T
        D=B*R
        assert D>0 and T>0
        H=T*A/B-loss
        sigma=H/R
        E=n*H**2/(T*R)+cap*loss-loss**2/T-corr
        raw=4*b*D**2*(b-(1+p/(n*b))*E-
                        (Hc*(e+sigma)**2+C*(e-sigma)**2)/(4*b))
        E2=n*(T*A-2*loss*B)*A*R+loss**2*B*D+(cap*loss-corr)*D**2
        S=T*A-loss*B
        assert E2==E*D**2
        assert raw==4*b*b*D**2-4*b*(1+p/(n*b))*E2-Hc*(e*D+S)**2-C*(e*D-S)**2
        stats['quartic points']+=1
        return raw
    vals=[diff(T+Q(i-3,128)) for i in range(7)]
    for _ in range(5):
        vals=[a-b for a,b in zip(vals,vals[1:])]
    assert vals==[0,0]
    # Confirm the coefficient-ratio upper bound using interpolation.
    L,U=T-Q(1,16),T+Q(1,16)
    def SD(x):
        A=1-b-(1-b/n)*x/d
        B=1-2*x/d
        return x*A-loss*B,B*(n-x)
    endpoints=list(zip(SD(L),SD(T),SD(U)))
    cols=[(a,4*m-a-z,z) for a,m,z in endpoints]
    assert min(cols[1])>0
    bound=max(s/q for s,q in zip(*cols))
    for r in range(11):
        v=Q(r,10)
        s,q=SD((1-v)*L+v*U)
        assert s<=bound*q
        stats['ratio points']+=1


def gap(d,n,b,T,H,loss,stats):
    # Compare squared count polynomials and a direct two-group mixture.
    P=T-H
    V=b*T*(1-T/n)-H**2
    J=P*(P-1)+V
    D=H-b*(1-T/n)
    for a,u in ((Q(7,2),Q(4,3)),(Q(4),Q(9,4)),(Q(5,2),Q(3))):
        for j in range(max(2,int(P)-3),int(P)+1):
            l=j+3
            Pi=lambda k:V+(P-k)*(P-k-1)
            diff=Q(1,j+1)-Q(1,l+1)
            old=(u*Pi(j)/(j*(j+1))+a*Pi(l)/(l*(l+1))-2*D*diff)/(a+u)
            alpha=(u/(j*(j+1))+a/(l*(l+1)))/(a+u)
            beta=(u/(j+1)+a/(l+1))/(a+u)
            gamma=-diff/(a+u)
            assert old==1+alpha*J-2*beta*P+2*gamma*D
            z=1-2*gamma*b
            y=alpha*(b-1)-2*beta+2*gamma*b/n
            c=alpha+2*beta+2*gamma
            r=alpha*(1-b/n)-2*y/d-c*(1-b/n)/d-2*alpha*(1-b)-4*alpha*loss/d
            s=y-2*z/d+c*(1-b)+2*(alpha+c/d)*loss
            assert old*(1-2*T/d)==r*T*T+s*T+z-c*loss
            stats['two group identities']+=1


def audit(d,n,stats):
    b=Q(d+1-n,d)
    k=2*b-1-b/n
    eta=1-b
    theta=eta/(1-b/n)
    g=lambda v:eta-k*v/(1-2*v)
    assert k>0 and theta< Q(1,2)
    envelope(n,b,g,theta,stats)
    for j in range(6):
        t=theta*(13+j)/20
        delta=theta*(j+1)/36
        a=1+j
        v=[t-delta]*a+[t+delta*a/(d-a)]*(d-a)
        if j==2:
            v[0]=Q()
            v[-1]+=t/5
        T=sum(v)
        t=T/d
        H=sum(x*g(x) for x in v)
        y=min(v)
        M=max(v)+Q(1,128)
        assert 0<T<n and 0<H and t<M<Q(1,2)
        L=lambda x:k*(x-t)**2/((1-2*t)**2*(1-2*x))
        loss=T*g(t)-H
        assert sum(L(x) for x in v)==loss
        for x in set(v):
            assert loss>=L(x)*(1+(1-2*x)/(d-1-2*T+2*x))
        phi=sum((g(x)-g(M))*L(x) for x in v)
        rh=sum((M-x)*(t-x)/(1-2*x) for x in v)
        assert rh==(1-2*M)*(1-2*t)*loss/k
        assert phi>=(1-2*M)*loss**2/(d*M-T)
        rem=(d-1)*M-T+y
        add=k**2*(rh-(M-y)*(t-y)/(1-2*y))**2/((1-2*t)**2*(1-2*M)*rem)
        assert phi>=(g(y)-g(M))*L(y)+add
        stats['dispersion checks']+=1
        # Upper envelopes, nonnegative repeat deficits and cancellation
        # in both the aggregate and the single largest-target inequality.
        h=[x*x/(1-2*x) for x in v]
        H0=sum(h)
        assert H0==T*T/(d-2*T)+loss/k
        weights=[d-n+1-2*T+2*(n-1)*x for x in v]
        allow=(d-2*T)*loss/k
        r=min(Q(1,2),allow/(2*sum(q*z for q,z in zip(weights,h))))
        deficits=[q*r for q in h]
        errors=[q-z for q,z in zip(h,deficits)]
        Z=sum(errors)
        slack=(d-n+1-2*T)*Z+2*(n-1)*sum(x*z for x,z in zip(v,errors))
        slack-=T*T-(n-1)*sum(x*x for x in v)
        assert slack==allow-sum(q*z for q,z in zip(weights,deficits))>=0
        upper=allow/(d-n+1-2*T+2*(n-1)*y)
        assert sum(deficits)<=upper
        top=max(v)
        left=top*(T-(n-1)*top)+sum((top-x)*(x+2*z) for x,z in zip(v,errors))
        right=2*top*T-(n-1)*top*top-(1-2*top)*H0
        assert left==right-2*sum((top-x)*z for x,z in zip(v,deficits))
        assert left>=right-2*(top-y)*upper
        stats['repeat deficit checks']+=1
        E=sum(x*g(x)**2 for x in v)+H**2/(n-T)
        cap=eta-g(M)
        corr=(g(y)-g(M))*L(y)
        assert E<=n*H**2/(T*(n-T))+cap*loss-loss**2/T-corr
        quartic(d,n,b,T,loss,cap,g(y),corr,stats)
        gap(d,n,b,T,H,loss,stats)
        stats['profiles']+=1
        stats['coordinates']+=d


def main():
    stats=Counter()
    for d,n in [(49,14),(53,15),(57,16),(62,17),(67,18),(71,19),
                (76,20),(85,22),(100,25),(145,33),(150,34),(181,39),
                (213,44)]:
        audit(d,n,stats)
    print('PASS',dict(stats))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
