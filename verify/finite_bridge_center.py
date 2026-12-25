"""Conditional diagonal estimates centered at the actual layer total.

All bounds use the same binary law as finite_bridge_tight.  The reference
scalar for the diagonal solve may depend on the unknown mean P.
"""
from fractions import Fraction as F
from finite_bridge_switch import I, UNIT, low, high, mag, TABLE
from finite_bridge_tight import arcs, box, sharpen
import finite_bridge_tight as tight


def intersect(a,b):
    if a.lo>b.hi or b.lo>a.hi:return None
    return I.raw(max(a.lo,b.lo),min(a.hi,b.hi))


def absorb(m,N,T,D,dmin,W,O,radius,norm,spread,lo,hi,log):
    """Symmetric splits on a fixed-size slice, centered at N/m."""
    L=I(1)
    frac=I(F(m-1,m))
    for step in range(15):
        tr=low(I(F(N*(m-N),m))-spread**2)
        if not (tr>F(10,7) and T>0 and L>W and dmin>0):return None
        A=high(W/L)
        dist=high(frac.sqrt()*spread)
        lo=max(lo,I(0),low(I(F(N,m))-dist))
        hi=min(hi,I(1),high(I(F(N,m))+dist))
        E=mag(1-2*I.span(lo,hi))
        dmin=max(dmin,low((1-E**2)/(4*(1+norm**2))))
        for _ in range(3):
            T=max(T,low((tr-D*norm**2)/frac))
            den=low(1-D/T-A)
            if den>0:D=min(D,high(1/(4*den)))
        radius=min(radius,high(norm/dmin.sqrt()))
        pos=high(O/(L*(1-A).sqrt()))
        neg=high(min(high(2*radius),high(norm*(2/dmin).sqrt()))+
                 pos*norm*(A/(1-A)).sqrt())
        x=low(I(F(7,10))-1/tr)
        base=low(4*x*x*(F(1,2)-3*x/4+x*x))
        if log is not None:
            log.append(('fixed',N,step,T,D,dmin,E,tr,L,pos,neg,radius,norm))
        for a,e,K0 in TABLE:
            if pos*pos<=a*base and neg*neg*max(min(N,m-N),K0)<=a*e*base:
                return step
        q=high(D/T)
        beta=low(1-2*q)
        if not beta>0:return None
        bar=high((2*spread*D.sqrt()/T+2*q*E/(beta*T.sqrt()))*norm)
        err=high((E*radius+q*bar)/beta)
        if not (err<1 and bar<1):return None
        shift=high(D*radius)
        lo=low(lo-shift)
        hi=high(hi+shift)
        spread=high(spread+D.sqrt()*norm)
        T=low(T*(1-bar))
        D=high(D*(1+err))
        dmin=low(dmin*(1-err))
        L=low(L*(1-err))
        radius=high((err+bar)/((1-err)*T.sqrt()))
        norm=high(E*norm/(beta*(T*(1-err)).sqrt()))
    return None


def local(m,T0,T1,Dm,Dp,y,Y,M,R,gap,A1,A2,V,extra,osc,wc,rscale,cases,log,params=None):
    T=I.span(T0,T1)
    beta=low(1-2*Dp/T0)
    if not beta>0:return None
    root=I(m).sqrt()
    P=m*y+I.span(-M,M)*root
    half=I(F(3,2))
    size=I(F(m-1,m))
    def one(N,delta):
        mean=(N-delta)/m
        m2=high(M*M-m*(mean-y)**2)
        if m2<0:return -1
        M0=high(m2.sqrt())
        Yc=intersect(Y,mean+I.span(-M0,M0)*size.sqrt())
        if Yc is None:return -1
        zeta=intersect(I.span(-1,1),delta*I.span(F(2,3),2))
        if zeta is None:return -1
        b=delta/T
        dref=mean*(1-mean)/(1-R)
        ddev=high((mag(1-mean-Yc)*M0+mag(dref)*gap)/(1-R))
        spread=high(M0+mag(b)*ddev+mag(zeta)*Dp.sqrt()*A2)
        eta=((1-2*mean)*b-dref*(delta**2-V)/T**2)/size
        E=mag(1-2*Yc)
        residual=high(2*mag(b)*Dp.sqrt()*M0 + E*mag(zeta)*A2+
                      Dp.sqrt()*ddev*(mag(delta**2-V)/T0**2+mag(eta)/T0)+
                      Dp*A2*(2*mag(delta*zeta-V)/T0+mag(zeta**2-V-extra)*A1))
        psi=high(residual/beta)
        err=high(psi/Dm.sqrt())
        bar=high(psi/T0.sqrt())
        minT=low(T0*(1+low(eta)-bar))
        floor=low(1+low(eta)-err)
        upper=high(1+high(eta)+err)
        if log is not None:log.append(('layer',N,delta,M0,ddev,spread,eta,psi,minT,floor))
        if not (minT>0 and floor>0):return None
        norm=high(psi/(minT*floor).sqrt())
        radius=high(err/(floor*minT.sqrt()))
        W=high(wc/floor)
        O=high(osc/floor)
        p=Yc+I.span(Dm,Dp)*(b+I.span(-A1,A1)*zeta)
        return absorb(m,N,minT,high(Dp*upper),low(Dm*floor),W,O,
                      radius,norm,spread,low(p),high(p),log)
    def certify(N,delta,depth=0):
        ans=one(N,delta)
        if ans is not None:return ans
        if depth==4:return None
        mid=low((low(delta)+high(delta))/2)
        left=certify(N,I.span(delta,mid),depth+1)
        if left is None:return None
        right=certify(N,I.span(mid,delta),depth+1)
        if right is None:return None
        return max(left,right)
    results=[-1]
    for N in range(-1,m+2):
        delta=intersect(N-P,I.span(-half,half))
        if delta is None:continue
        if N<=0 or N>=m:return None
        ans=certify(N,delta)
        if ans is None:return None
        results.append(ans)
    return max(results)


def refine(*args):
    return tight.refine(*args,local=local)
