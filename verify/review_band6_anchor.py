"""Count the non-anchor high labels via both one-direction criteria."""
from anchor_rational import F,lo,hi,root,sqrt


def count_upper(a,h,x,z,E,b,sigs,sig0,Elow,bmax,U):
    mu=z*h*h
    st=max(sig0,min(sigs,b*z/E))
    J=lo((1-(mu/(2*b-mu))**2)/4)
    first=(E+st)**2/(4*b*J*(b+st**2/z))
    P=F(5,4)
    dual=mu/b
    c0=hi(F(4,3)+F(19,2)*dual*sqrt(sqrt(dual)))
    vv=4*x*U/(E+sigs)**2
    c1=P+F(15,4)/(1+F(3,2)*vv)
    sq=max((E-sig0)**2,(sigs-Elow)**2)
    num=P*z+(c0*(E+sigs)**2+c1*sq)/(4*b)
    second=num/((1+P*x*a*a/bmax)*(b+sig0**2/z))
    count=hi(min(first,second))
    # h' = integer number of additional high labels. Since r<=1/a,
    # h' < count/a.  An exact integer endpoint is excluded.
    top=F(-((-count/a)//1)-1)
    assert top>=0
    return min(count,top*h)


def anchor(a,h,x,z,E,b,sigs,sig0,Elow,bmax,rmax,tau0,U,g,l,V,H,kap,support=False,extra_high=None,shrink=0,physical_floor=False,physical_n=None,sign_room=None,both_mates=False):
    assert 0<a<=h and 0<x<=z and 0<Elow<=E and b<=bmax and 0<=sig0<=sigs
    assert rmax*z<1 and 2*tau0<1 and z*h*h<b
    mu=z*h*h
    count=count_upper(a,h,x,z,E,b,sigs,sig0,Elow,bmax,U)
    if support:
        if extra_high is not None:
            assert extra_high>=0
            count=min(count,h*extra_high)
        # Concavity gives G <= g(T/(d-h')).  The count bound is weak,
        # so floor the upper bound rather than excluding integer equality.
        G0=a*root(U*(1-rmax*z)/rmax)
        if G0<h*E and 2*h*E<1-bmax*mu:
            t0=(h*E-G0)/(1-bmax*mu-2*G0)
            top=max(F(0),1-a*l/t0)/a**2
            count=min(count,top,h*((top/a)//1))
    km=2*bmax-1-x*a*a*b
    cap=hi(1/(2*b))
    assert 0<km<1 and cap<1
    for _ in range(7):
        t2=rmax+h*count*max(0,cap-shrink)
        if (1-z*t2)*2*b<=mu:break
        cap=min(cap,hi(1/(4*b-mu/(1-z*t2))))
        r0=z*sqrt(bmax*t2/(1-z*t2))
        assert 2*b>km*cap
        cap=min(cap,hi(h*(E+r0)/(2*b-km*cap)))
    for _ in range(8):
        t2=rmax+h*count*max(0,cap-shrink)
        if (1-z*t2)*2*b<=mu:break
        iq=mu/(1-z*t2)
        AS=z*sqrt(bmax*t2/(1-z*t2))
        D=2*b-km*cap-2*bmax*iq
        if D<=0:break
        ls,hs=F(0),cap
        for _ in range(9):
            e=(ls+hs)/2
            if support:
                inv=iq/(1+e*iq)
                den=2*b*(1-inv)-km*cap
                rhs=h*E+sqrt(bmax*max(0,inv-x*a*a)*max(0,1-4*b*e/(1+e*iq)))
            else:
                den=D
                rhs=h*(E+AS*sqrt(max(0,1-4*b*e/(1+cap*iq))))
            if e*den>=rhs:hs=e
            else:ls=e
        cap=min(cap,hi(hs))
        if cap<tau0:break
    if support and not count:
        cap=min(cap,hi(h*(E+sigs)/(1-mu+2*h*sigs)))
    elif cap>=tau0:return None
    # Subsequent exchange and cap checks use the unique high label.
    base=l*a
    svr=hi(h**4*(1-2*base)**2*V/(2*kap*H))
    if support:
        high=rmax*h
        diff=max(0,(h*E-(1-bmax*mu)*base)/(1-2*base)-G0)
        # H_eq-H <= T*(g(T/d)-G_min), and the maximum label contributes
        # one nonnegative term to this exact sum of weighted squares.
        gap=hi(rmax/a**2*diff*(1-2*base)**2/kap)
        svr=min(svr,hi(gap*h**3))
        cap=min(cap,hi(high-gap+sqrt(gap*(1-2*high+gap))))
    iq=mu/(1-z*rmax)
    sp=h/x-a**3
    sm=max(0,a/z-h**3)
    def extra(raw):
        left=max(raw,base)
        if left>cap or sp>=1:return 0
        dm=1-sm*(1-2*cap)-2*base
        if dm<=0:return 0
        def ev(t):
            return 2*base-(base*base+svr)/t-sp*t
        return 2*(1-cap)*kap*max(0,min(ev(left),ev(cap)))/dm
    if physical_n is not None:
        # A=n-T once the maximum is the unique high label. Retain t
        # in both factors of the radical and in the denominator on the left.
        n=physical_n
        assert support and physical_floor and x*h*h<=F(1,n)<=z*a*a
        tmax=rmax/a**2
        A0,A1=n-tmax,n-l/h**2
        assert 0<A0<=A1 and 0<cap<F(1,2)
        eta0,eta1=1-bmax,1-b
        s0,s1=a*sig0,h*sigs
        D0,D1=eta0+s0,eta1+s1
        def evaluate(t,c):
            inv=1/(A0+t)
            den=2*(b if inv<=1 else bmax)*(1-inv)-km*c+extra(t)
            factor=max(0,1-4*b*t/(1+t/A0))
            rhs=eta1+sqrt(bmax*max(0,inv-F(1,n))*factor)
            rad=factor*max(0,1-t/tmax)/(1+t/A1)
            q=sqrt(bmax*rad/U)-1
            bound=1+max(q*s0/(eta1+s0),q*s1/(eta0+s1))
            return den,rhs,bound
        ratio=cap/D0
        for _ in range(3):
            ls,hs=F(0),cap
            for _ in range(11):
                e=(ls+hs)/2
                den,rhs,_=evaluate(e,cap)
                if e*den>rhs:hs=e
                else:ls=e
            cap=min(cap,hi(hs))
            ls,hs=F(0),min(ratio,cap/D0)
            for _ in range(11):
                e=(ls+hs)/2
                den,_,bound=evaluate(e*D0,cap)
                if e*den>bound:hs=e
                else:ls=e
            ratio=min(ratio,hi(hs))
            cap=min(cap,hi(ratio*D1))
        S=hi(min(1,km*ratio/(1-2*cap)))
        floorG=lo(max((1-S)*eta0-S*s1,(eta0-(1-b/n)*cap)/(1-2*cap)))
        if -eta1*floorG>b/n:
            if sign_room is None:return None
            # A positive mate of a negative label in a bad pair must
            # have X=eta-g_i in [0,z). Keep its reciprocal remainder.
            zmate=eta1+b/(n*floorG)
            q=kap*base/(1-2*base)
            if not 0<zmate<min(q,D0) or (D0-zmate)*(q-zmate)**2<sign_room*(km+2*zmate):
                if not both_mates:return None
                from review_band4_mate import excluded
                if 2*h*rmax>=1:return None
                qhi=km*h*rmax/(1-2*h*rmax)
                if not excluded(eta0,eta1,b/n,floorG,q,qhi,D0,km,sign_room):return None
        return dict(S=S,floorG=floorG,tcap=cap,Tup=rmax)
    AS=z*sqrt(bmax*rmax/(1-z*rmax))
    for _ in range(3):
        D=2*b-km*cap-2*bmax*iq
        ls,hs=F(0),cap
        for _ in range(8):
            e=(ls+hs)/2
            if e*(D+extra(e))>=h*(E+AS*sqrt(max(0,1-4*b*e/(1+cap*iq)))):hs=e
            else:ls=e
        cap=min(cap,hi(hs))
    for _ in range(4):
        D=2*b-km*cap-2*bmax*iq
        ls,hs=F(0),cap/(a*(Elow+sig0))
        for _ in range(9):
            e=(ls+hs)/2
            val=4*b*e*a*(Elow+sig0)/(1+cap*iq)
            co=sqrt(bmax*max(0,1-val)/U)-1
            if e*(D+extra(e*a*(Elow+sig0)))>=max(1+co*sig0/(E+sig0),1+co*sigs/(Elow+sigs)):hs=e
            else:ls=e
        cap=min(cap,hi(h*(E+sigs)*hs))
    S=hi(min(1,km*hs/(1-2*cap)))
    floorG=lo(max((1-S)*a*Elow-S*h*sigs,(a*Elow-cap)/(1-2*cap)))
    if physical_floor:
        assert cap<F(1,2)
        floorG=max(floorG,lo((1-bmax-(1-x*a*a*b)*cap)/(1-2*cap)))
    if -(h*E if support else g)*floorG>x*a*a*b:return None
    return dict(S=S,floorG=floorG,tcap=cap,Tup=rmax)
