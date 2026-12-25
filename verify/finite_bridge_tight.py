"""Adaptive central intervals and signed diagonal control for short rows."""
from fractions import Fraction as F
from finite_bridge_rotate import (I, low, high, positive, plus, times, mul, der,
                                  value, fraction, proves)
from finite_bridge_thin import rightmost
from finite_bridge_switch import absorb, mag


def sharpen(arcs,gap,upper):
    for _ in range(10):
        c=low((gap+upper)/2)
        if all(positive(plus(z,times(-c,h)),18) for z,h,_ in arcs):gap=c
        else:upper=c
    return gap


def box(num,den,l,r):
    m=(l+r)/2
    a,b=fraction(num,den,l,m),fraction(num,den,m,r)
    if a is None or b is None:return None
    return I.raw(min(a.lo,b.lo),max(a.hi,b.hi))


def width(poly,cap):
    if not cap>F(1,32):return None
    l,r=0,63
    if not rightmost(poly,cap,low(cap*r/64)):return None
    while r-l>1:
        mid=(l+r)//2
        if rightmost(poly,cap,low(cap*mid/64)):r=mid
        else:l=mid
    return low(cap*r/64)


def arcs(P,Q,arcs,G,C,H,r,log):
    wl=width(P[0],I(1))
    wr=width(P[1],r)
    if wl is None or wr is None:return
    for _ in range(9):
        if wl>=F(7,10) or wr>=F(7,10):return
        rat=box(mul(C,G),H,-wl,wr)
        if rat is None or not (rat>0 and rat<1):return
        f=low((1+(1-high(rat)**2).sqrt())/2)
        test=[plus(qc,times(f-1,hc)) for qc,(_,hc,_) in zip(Q,arcs)]
        a=width(test[0],I(1))
        b=width(test[1],r)
        if a is None or b is None:return
        if a<=wl and b<=wr:
            if log is not None:log.append(('widths',wl,wr,rat))
            yield wl,wr
            return
        wl=max(wl,a)
        wr=max(wr,b)


def factor(num,den,l,r):
    """Return K with numerator <= K*denominator over a closed interval."""
    top=I(1)
    def ok(k):
        row=plus(times(k,den),times(-1,num))
        return (proves([low(a) for a in row],I(0),r,18)
                and proves([low(a if i%2==0 else -a) for i,a in enumerate(row)],
                           I(0),-l,18))
    for _ in range(13):
        if ok(top):break
        top=top*2
    else:return None
    lo=I(0)
    for _ in range(10):
        mid=(lo+top)/2
        if ok(mid):top=mid
        else:lo=mid
    return high(top)


def refine(m,G,A,C,H,N,Y,W,D,R,rat,l,r,log,Z0,Z1,*,local=None):
    total=high(m*R)
    f=low((1+(1-high(rat)**2).sqrt())/2)
    if total<=f:return -1
    gap=high(total-f)
    U=[I(1),I(1)]
    UA=mul(U,A)
    CG=mul(C,G)
    GG=mul(G,G)
    UH=mul(U,H)
    # The stationarity search gives a trial anchor only.
    dg=plus(mul(der(N),H),times(-1,mul(N,der(H))))
    a,b=l,r
    for _ in range(24):
        mid=low((a+b)/2)
        if value(dg,mid)>0:a=mid
        else:b=mid
    center=low((a+b)/2)
    z=low(value(CG,center)/value(H,center))
    y=low(value(UA,center)/value(G,center))
    dr=plus(CG,times(-z,H))
    dy=plus(UA,times(-y,G))
    dd=plus(times(R,H),times(-1,N))
    dd[0]=(Z0-(1-total)*H[0])/m
    dd[1]=(Z1-(1-total)*H[1])/m
    # A strictly positive auxiliary reserve is paid once per coordinate.
    extra=I(F(1,50000))
    den=mul(GG,plus(dd,times(extra/m,H)))
    gap=high(gap+extra)
    kr=factor(mul(U,dr,dr),den,l,r)
    ky=factor(mul(H,dy,dy),den,l,r)
    if kr is None or ky is None:return None
    Z=high((kr*gap).sqrt())
    M=high((ky*gap).sqrt())
    Dm=low(D)
    Dp=min(high(D),high(1/(4*(1-R))))
    span=high(high(rat)-low(rat))
    osc0=min(span,high(Z*(2/Dm).sqrt()))
    T0=max(low(m*Dm),low(f/high(rat)**2),
           low(m*y*(1-y)-mag(1-2*y)*I(m).sqrt()*M-M*M+Dm*f))
    T1=min(high(m*Dp),high(total/low(rat)**2))
    if T0>T1:return -1
    t0=low(T0.sqrt())
    # The comparison with a fixed reference requires the uncentered
    # estimate. The range bound only controls deviations about the mean.
    avg=I.raw(max(rat.lo,(z-Z/t0).lo),min(rat.hi,(z+Z/t0).hi))
    Z=min(Z,high(span*T1.sqrt()/2))
    v0=low(T0*(1-total))
    v1=high(T1*(1-f+Z*Z))
    if log is not None:log.append(('deviation',center,M,Z,ky,kr,T0,T1,v0,v1))
    if not (v0>0 and v1<F(1,2)):return None
    slack=high((F(1,512)+max(I(0),high(v1-F(1,4)))/8)*
               (2+2*v1/(F(3,4)-v1)))
    fac=high(1+slack/v0)
    wc=high(fac*Z*Z/(1-total+Z*Z))
    rscale=high((fac/(1-total)).sqrt())
    osc=high(osc0*rscale)
    S=I.span((T0-v1).sqrt(),(T1-v0).sqrt())
    A1=high(high(S)*min(osc0,mag(rat-avg))/v0)
    A2=high(high(S)*Z/v0)
    B1=high(F(3,2)/T0+A1)
    B2=high((F(9,4)/T0+A2*A2).sqrt())
    E=mag(1-2*Y)
    C1=high(F(3,2)*mag(1-2*y)+2*M*Dp.sqrt()*B2+Dp*B2*B2)
    tr=low(T0-Dp*total-C1)
    q=high(Dp/T0)
    beta=low(1-2*q)
    if not beta>0:return None
    C2=high((E*B2+Dp*B1*(F(3,2)/t0+A2))/beta)
    bar=high(C1/T0+2*q*C2/t0)
    if local is None and not (bar<1 and tr>F(10,7)):return None
    T=low(T0*(1-bar))
    spread=high(M+Dp.sqrt()*B2)
    V=I.span(v0,v1)
    extra=I.span(0,slack)
    invT=1/I.span(T0,T1)
    rfac=S/V
    cases=[]
    parts=10
    for i in range(parts):
        a=low(l+(r-l)*i/parts)
        b=high(l+(r-l)*(i+1)/parts)
        p=fraction(UA,G,a,b)
        Di=fraction(UH,GG,a,b)
        ri=fraction(CG,H,a,b)
        if any(x is None for x in (p,Di,ri)):return None
        Di=I.raw(max(Di.lo,Dm.lo),min(Di.hi,Dp.hi))
        E0=1-2*p
        dev=ri-avg
        if dev.lo>osc0.hi or dev.hi<-osc0.hi:continue
        dev=I.raw(max(dev.lo,-osc0.hi),min(dev.hi,osc0.hi))
        Ai=-rfac*dev
        B=I.span(min(I(0),low(F(1,2)/T1+Ai)),max(I(0),high(F(3,2)/T0+Ai)))
        cases.append((p,Di,E0,dev,Ai,B))
    if not cases:return -1
    if local is not None:
        return local(m,T0,T1,Dm,Dp,y,Y,M,R,gap,A1,A2,V,extra,osc,wc,rscale,
                     cases,log,(UA,G,UH,CG,H,l,r,ky))
    results=[]
    for sign in (-1,1):
        lower=I(1);upper=I(0);dcap=I(0);floor=I(1);rad=I(0)
        above=below=I(0)
        for p,Di,E0,dev,Ai,B in cases:
            bb=sign*B
            pn=p+Di*bb
            lower=min(lower,low(pn))
            upper=max(upper,high(pn))
            left,right=low(bb),high(bb)
            cmin=min(low(E0*left-Di*left**2),low(E0*right-Di*right**2))
            cmax=min(high(E0*bb),high(E0**2/(4*Di)))
            F0=I.span(cmin,cmax)+Di*(V*(invT+Ai)**2+extra*Ai**2)
            Q=Di*invT
            chi=(F0+I.span(-bar,bar)*Q)/(1-2*Q)
            if not 1+chi>0:return None
            r0=high((bar-low(chi))/(1+low(chi)))
            r1=high((bar+high(chi))/(1+high(chi)))
            rad=max(rad,r0,r1)
            floor=min(floor,low(1+chi))
            dcap=max(dcap,high(Di*(1+chi)))
            ratio=dev/(1+chi)
            above=max(above,high(ratio))
            below=max(below,high(-ratio))
        newW=high(wc/floor)
        newO=min(high(osc/floor),high((above+below)*rscale))
        newrad=high(rad/T.sqrt())
        norm=high(C2/(T*floor).sqrt())
        if log is not None:
            log.append(('tight',m,sign,T,lower,upper,bar,floor,newW,newO,newrad,norm))
        step=absorb(m,T,dcap,lower,upper,tr,newW,newO,I(1),newrad,norm,
                    log,spread=spread)
        if step is None:return None
        results.append(step)
    return max(results)
