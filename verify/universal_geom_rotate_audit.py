"""Exact independent checks of three rank-two kernels expanded to six layers."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import floor


def weighted(w,y):
    return sum(a*b for a,b in zip(w,y))


def audit(d,n,values,counts,center,vcut,stats,marked=None):
    b=Q(d+1-n,d)
    u=1-b/n
    g=lambda x:((1-b)-u*x)/(1-2*x)
    h0=[g(x) for x in values]
    p=[x*(1-g(x)) for x in values]
    T=weighted(counts,values)
    H=weighted(counts,[x*g(x) for x in values])
    G=H/T
    U=u-2*G
    X=[x/T for x in values]
    h=[G-v for v in h0]
    law=[x*k for x,k in zip(X,counts)]
    assert weighted(law,h)==0
    c=weighted(law,[v/(1-2*x) for v,x in zip(h,X)])/(1+weighted(law,[1/(1-2*x) for x in X]))
    f=[(v-c)/(1-2*x) for v,x in zip(h,X)]
    e=[v-z for v,z in zip(h,f)]
    assert c==weighted(law,f)==weighted(law,[x*v for x,v in zip(X,f)])
    ids=range(len(values))
    pairs=list(product(ids,repeat=2))
    def rows(W):
        return [sum((counts[j]-(i==j))*W[i,j] for j in ids) for i in ids]
    W={(i,j):p[i]*p[j]-values[i]*values[j]*(b/n+h0[i]*h0[j]) for i,j in pairs}
    J=weighted(counts,rows(W))
    P=weighted(counts,p)
    V=J+P-P**2
    D=(P*(T-1)-J)/T
    baseJ=J
    mu=Q(0)
    target_p=p
    target_W=W
    if marked is not None:
        qsel=marked*(1-g(marked))
        high=(1-g(marked))
        p1=[x*(u-g(x)-g(marked))/high for x in values]
        P1=weighted(counts,p1)
        m1=(baseJ/high-(T-1)*P1)/T
        totalP=P+qsel
        totalV=b*(T+marked)*(1-(T+marked)/n)-(H+marked*g(marked))**2
        totalD=H+marked*g(marked)-b*(1-(T+marked)/n)
        assert m1==((T+marked-1)*(g(marked)+b/n)-totalD)/high
        delta=1-qsel-(b*T/n+g(marked)*H)/high
        assert P1+1==totalP+delta
        var1=(P1-floor(P1))*(1+floor(P1)-P1)
        J1=P1*(P1-1)+var1
        lam=m1/P1
        selected={(i,j):W[i,j]+lam*values[i]*values[j]*(f[i]+f[j]) for i,j in pairs}
        assert weighted(counts,rows(selected))==baseJ
        assert [P1*x/baseJ for x in rows(selected)]==p1
        assert all(qsel*px==x*marked*(u-g(x)-g(marked)) for x,px in zip(values,p1))
        P=(P-qsel*P1)/(1-qsel)
        J=(baseJ-qsel*J1)/(1-qsel)
        V=J+P-P**2
        assert P==totalP-qsel*delta/(1-qsel)
        assert V==(totalV-qsel*var1-qsel*delta**2/(1-qsel))/(1-qsel)
        mu=-qsel*lam*J1/((1-qsel)*J)
        D=(D+qsel*m1)/(1-qsel)+mu*P
        target_p=[(a-qsel*b1)/(1-qsel) for a,b1 in zip(p,p1)]
        target_W={ij:(W[ij]-qsel*J1*selected[ij]/baseJ)/(1-qsel) for ij in pairs}
        for j in range(floor(P)-3,floor(P)+4):
            k=floor(P1+1)
            interp=(k-j)*(k-j-1)+2*(k-j)*(P1+1-k)
            assert totalV+(totalP-j)*(totalP-j-1)==(
                (1-qsel)*(V+(P-j)*(P-j-1))+qsel*interp)
    # Choose a reference with a different mean, variance and D.
    pr=P+Q(1,2000)
    dr=D-Q(1,2000)
    vr=V-vcut
    jr=pr*(pr-1)+vr
    m=round(pr)
    K=[m-1,m,m+1]
    pi=[(vr+(pr-m)**2-(pr-m))/2,1-vr-(pr-m)**2,(vr+(pr-m)**2+(pr-m))/2]
    if min(pi)<=0:return False
    wo=[k*t for k,t in zip(K,pi)]
    theta=[k*(k-1)*t/jr for k,t in zip(K,pi)]
    omega=[(pr*t-r)/dr for t,r in zip(theta,wo)]
    # Solve both interpolation systems by explicit elimination.
    l1=center
    R=pr-dr
    l2=(jr-(m-2)*R-wo[1]*l1)/(2*wo[2])
    l0=(R-wo[1]*l1-wo[2]*l2)/wo[0]
    L=[l0,l1,l2]
    s1=[l*l for l in L]
    C=weighted(omega,s1)/(2*weighted(omega,L))
    q=weighted(theta,s1)-2*C*weighted(theta,L)
    N=C*C+q
    Nu=[l*l-2*C*l-q for l in L]
    gain=3*max(X)+abs(mu)
    lhs=2*abs(C)*((1+abs(mu))*max(X)+gain)+gain**2
    if min(q,Nu[0])<=0 or lhs>q*(1-max(X)):return False
    assert Nu[1]<0<Nu[2]
    assert weighted(omega,L)==weighted(theta,L)==1
    assert weighted(omega,Nu)==weighted(theta,Nu)==0
    assert sum(omega)==0 and sum(theta)==1
    w=[P*t-D*r for t,r in zip(theta,omega)]
    assert min(w)>0 and sum(w)==P
    assert weighted(w,L)==P-D and weighted(w,Nu)==0
    A=sum(counts[i]*values[i]**2*f[i]**2 for i in ids)
    assert (c*T)**2<=max(X)*A
    assert sum(counts[i]*values[i]**2*e[i]**2 for i in ids)<=9*max(X)**2*A
    e=[y+mu*z for y,z in zip(e,f)]
    assert sum(counts[i]*values[i]**2*e[i]**2 for i in ids)<=gain**2*A
    # Expand the common quadratic correction as a matrix.
    M={(i,j):values[i]*values[j]*(q*f[i]*f[j]-C*(f[i]*e[j]+e[i]*f[j])-e[i]*e[j])/(U*N)
       for i,j in pairs}
    diff=weighted(counts,rows(M))
    assert diff<=0
    pm=[Q(0) for _ in ids]
    joint={ij:Q(0) for ij in pairs}
    raw=actual=skew=budget=Q(0)
    tail=Counter()
    for t,r,ws,l,nu in zip(theta,omega,w,L,Nu):
        a=[U+l*x+y for x,y in zip(f,e)]
        v=[(C*l+q)*x+(l-C)*y for x,y in zip(f,e)]
        # v is the unnormalized column, divided by sqrt(N) in the law.
        B={(i,j):values[i]*values[j]*(a[i]*a[j]-v[i]*v[j]/N)/U for i,j in pairs}
        for i,j in pairs:
            assert B[i,j]==W[i,j]+(l-1+mu)*values[i]*values[j]*(f[i]+f[j])+nu*M[i,j]
        S=weighted(counts,rows(B))
        assert S==baseJ+nu*diff and S>0
        ma=weighted(law,a)
        mv=weighted(law,v)
        delta=ma*ma-mv*mv/N
        y=[(ma*x-mv*z/N)/delta for x,z in zip(a,v)]
        z=[(ma*zz-mv*xx)/delta for xx,zz in zip(a,v)]
        assert weighted(law,y)==1 and weighted(law,z)==0
        if not all(y0*y0*N>z0*z0 and y0>0 for y0,z0 in zip(y,z)):return False
        # Directly normalize the two rank-one products.
        Y=[x*j for x,j in zip(X,y)]
        zz=[v/t for v,t in zip(z,y)]
        edges={(i,j):Y[i]*Y[j]*(1-zz[i]*zz[j]/N) for i,j in pairs}
        norm=weighted(counts,rows(edges))
        assert all(B[h]/S==edges[h]/norm for h in pairs)
        avg=1+J*t/ws
        j=floor(avg)
        if not 2<=j<n:return False
        budget+=t*(V+(P-j)*(P-j-1))/(j*(j+1))+2*D*r/(j+1)
        for k,a0 in ((j,j+1-avg),(j+1,avg-j)):
            mass=ws*a0/k
            prob=mass*S/baseJ
            assert prob>=0
            raw+=mass
            actual+=prob
            skew+=mass*nu
            for i,edge in enumerate(rows(edges)):
                pm[i]+=prob*k*edge/norm
            for ij in pairs:
                joint[ij]+=prob*k*(k-1)*edges[ij]/norm
            tail['integer_layers']+=1
            tail['ordered_pairs']+=sum(counts)*(sum(counts)-1)
    assert skew>=0 and raw==1-budget and actual==raw+skew*diff/baseJ
    if raw>1:return False
    assert 0<actual<=raw<=1 and pm==target_p and joint==target_W
    stats.update(tail)
    stats['profiles']+=1
    if marked is not None:
        stats['conditioned']+=1
    return True


def main():
    stats=Counter()
    for d,n in ((58,16),(72,19),(100,25),(101,25),(106,26),(150,34),(163,36),
                (194,41),(201,42),(216,44)):
        passed=0
        for v in range(59,72):
            t=Q(n*v,100*d)
            shift=Q(v%4+1,100)
            values=[t-shift,t-shift/3,t,t+shift/3,t+shift]
            counts=[2,3,d-10,3,2]
            for center in (Q(1),Q(3,2),Q(2),Q(0)):
                if audit(d,n,values,counts,center,Q(1,40),stats):
                    passed+=1
                    break
            counts[2]-=1
            for center in (Q(1),Q(3,2),Q(2),Q(0)):
                if audit(d,n,values,counts,center,Q(1,40),stats,Q(1,50)):
                    passed+=1
                    break
        assert passed>0,(d,n)
        print('cell',d,n,'profiles',passed,flush=True)
    print('PASS six-layer identities',dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    main()
