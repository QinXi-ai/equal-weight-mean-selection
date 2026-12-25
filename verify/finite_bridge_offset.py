"""Use the regression value at the arithmetic mean in every secant."""
from fractions import Fraction as F
from finite_bridge_center import absorb, intersect, arcs, box, sharpen
from finite_bridge_gradient import hull
from finite_bridge_switch import I,low,high,mag
import finite_bridge_gradient as grad
import finite_bridge_tight as tight


def offset(m,N,mean,delta,zeta,sub,M0,Yc,d,dy,ry,t0,t1,V,extra,W0,O0,Ai,
           k,rho,deltaD,beta,log):
    rows=[item for item in sub if intersect(item[0],mean) is not None]
    if not rows:return -1
    d0=intersect(hull([x[1] for x in rows]),d)
    if d0 is None:return -1
    rad=high((high(dy)-low(dy))*I(m).sqrt()*M0/2)
    T=intersect(I.span(t0,t1),m*d0+I.span(-rad,rad))
    if T is None:return -1
    t=low(T)
    dmin,D=low(d),high(d)
    ratio=(T-V).sqrt()/V
    bound=high(M0*(rho*(D/t).sqrt()+mag(k)*deltaD/t))
    A0=I.span(-bound,bound)
    b0=delta/T+zeta*A0
    nu=V+extra
    const=(delta**2-V)/T**2+2*(delta*zeta-V)*A0/T+(zeta**2-nu)*A0**2
    eta=((1-2*mean)*b0-d0*const)/(1-d0/T)
    p0=mean+d0*b0
    cases=[]
    Fnorm=I(0)
    slope=I(0)
    for Y,Dc,_,_,_ in sub:
        Y=intersect(Y,Yc)
        Dc=intersect(Dc,d)
        if Y is None or Dc is None:continue
        e=Y-mean
        rp,dp=I(0),I(0)
        for i in range(5):
            # Hull all possible points on this fifth of the segment.
            t0a=F(i,5)
            t1a=F(i+1,5)
            xs=hull([(1-q)*mean+q*Y for q in (t0a,t1a)])
            hit=[v for v in sub if not (v[0].lo>xs.hi or v[0].hi<xs.lo)]
            if not hit:return None
            dp+=hull([v[3] for v in hit])/5
            rp+=hull([v[4] for v in hit])/5
        K=-ratio*rp
        A=intersect(Ai,A0+K*e)
        if A is None:continue
        U=1+dp*b0+Dc*zeta*K
        p=intersect(p0+U*e,Y+Dc*(delta/T+zeta*A))
        if p is None:continue
        L=(1-2*Y)*zeta-Dc*(2*(delta*zeta-V)/T+(zeta**2-nu)*(A+A0))
        J=-2*b0+K*L+dp*(eta/T-const)
        slope=max(slope,mag(U))
        Fnorm=max(Fnorm,high(Dc.sqrt()*mag(J)))
        cases.append((p,Dc,e,J,A))
    if not cases:return -1
    spread=high(M0*slope)
    psi=high(M0*Fnorm/beta)
    Q=high(D/t)
    pJ=hull([Di*J for p,Di,e,J,A in cases])
    bound0=high((high(pJ)-low(pJ))*I(m).sqrt()*M0/2)
    meanErr=min(high(psi/t.sqrt()),
           high((bound0/t+2*(D/t).sqrt()*deltaD*psi/(t*t.sqrt()))/(1-Q)))
    avg=I.span(-meanErr,meanErr)
    TT=low(t*(1+low(eta)-meanErr))
    if not TT>0:return None
    floor=I(2)
    radius=I(0)
    dc=I(0)
    dm=I(1)
    for p,Di,e,J,A in cases:
        q=Di/T
        chi=eta+(J*e-q*avg)/(1-2*q)
        if not 1+chi>0:return None
        floor=min(floor,low(1+chi))
        radius=max(radius,high(mag((J*e-(1-q)*avg)/(1-2*q))/low(1+chi)))
        dc=max(dc,high(Di*(1+chi)))
        dm=min(dm,low(Di*(1+chi)))
    if log is not None:log.append(('offset',N,delta,M0,spread,eta,psi,meanErr,TT,floor))
    pp=hull([x[0] for x in cases])
    return absorb(m,N,TT,dc,dm,high(W0/floor),high(O0/floor),
                  high(radius/TT.sqrt()),high(psi/(TT*floor).sqrt()),
                  spread,low(pp),high(pp),log)


def local(*args):
    return grad.local(*args,offset=offset)


def refine(*args):
    return tight.refine(*args,local=local)
