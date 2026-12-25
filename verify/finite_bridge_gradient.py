"""Retain the common signed derivative of r=W/D during regression."""
from fractions import Fraction as F
from finite_bridge_center import absorb, intersect, arcs, box, sharpen
from finite_bridge_rotate import I, low, high, der, mul, plus, times, fraction
from finite_bridge_switch import mag
import finite_bridge_tight as tight


def hull(xs):
    return I.raw(min(a.lo for a in xs),max(a.hi for a in xs))


def grids(UA,G,UH,CG,H,l,r,ky):
    # Y=UA/G, D=UH/G^2, r=CG/H.  All derivatives refer to Y.
    G2=mul(G,G)
    dy=plus(mul(der(UA),G),times(-1,mul(UA,der(G))))
    dd=plus(mul(der(UH),G),times(-2,mul(UH,der(G))))
    dr=plus(mul(der(CG),H),times(-1,mul(CG,der(H))))
    rows=((UA,G),(UH,G2),(CG,H),(dd,mul(G,dy)),(mul(dr,G2),mul(H,H,dy)))
    out=[]
    parts=32
    for i in range(parts):
        a,b=low(l+(r-l)*i/parts),high(l+(r-l)*(i+1)/parts)
        data=[fraction(x,y,a,b) for x,y in rows]
        if any(p is None for p in data):return None
        out.append(data)
    return out


def local(m,T0,T1,Dm,Dp,y,Y,M,R,gap,A1,A2,V,extra,osc,wc,rscale,cases,log,params,
          *,offset=None):
    grid=grids(*params)
    if grid is None:return None
    ky=params[-1]
    size=I(F(m-1,m))
    P=m*y+I.span(-M,M)*I(m).sqrt()
    half=I(F(3,2))
    # A pair of different labels only has one squared-deviation budget.
    pair=I(0)
    costs=[low((t[0]-y)**2) for t in grid]
    for i,t in enumerate(grid):
        for j,v in enumerate(grid[:i+1]):
            if not costs[i]+costs[j]>M**2:
                pair=max(pair,mag(t[2]-v[2]))
    def one(N,delta):
        mean=(N-delta)/m
        m2=high(M*M-m*(mean-y)**2)
        zeta=intersect(I.span(-1,1),delta*I.span(F(2,3),2))
        if zeta is None:return -1
        for iteration in range(5):
            if m2<0:return -1
            M0=high(m2.sqrt())
            Yc=intersect(Y,mean+I.span(-M0,M0)*size.sqrt())
            if Yc is None:return -1
            sub=[t for t in grid if intersect(t[0],Yc) is not None]
            if not sub:return -1
            d,r,dy,ry=(hull([x[i] for x in sub]) for i in range(1,5))
            d=intersect(d,I.span(Dm,Dp))
            if d is None:return -1
            if iteration==4 or not (0<r and r<1):break
            new=high(ky*(m*R-(1+(1-high(r)**2).sqrt())/2+F(1,50000))-
                     m*(mean-y)**2)
            if new>=m2:break
            m2=new
        # A secant from the common mean samples the derivatives on
        # progressively shorter intervals as its parameter approaches 0.
        bounds=[]
        for step in range(1,7):
            a=mean+I.span(-M0,M0)*size.sqrt()*step/6
            subset=[x for x in sub if not (x[0].lo>a.hi or a.lo>x[0].hi)]
            if not subset:return -1
            bounds.append([hull([x[i] for x in subset]) for i in (3,4)])
        dy,ry=(sum(t[i] for t in bounds)/6 for i in (0,1))
        D0,D1=low(d),high(d)
        t0=max(T0,low(m*D0))
        t1=min(T1,high(m*D1))
        if t0>t1:return -1
        T=I.span(t0,t1)
        beta=low(1-2*D1/t0)
        if not beta>0:return None
        b=delta/T
        rv=high(mag(ry)*D1.sqrt()*M0)
        dist=min(pair,high(high(r)-low(r)),high(mag(ry)*I(2).sqrt()*M0))
        W0=min(wc,high((1+high(extra)/low(V))*rv**2/(1-m*R+rv**2)))
        O0=min(osc,high(dist*rscale))
        ratio=(T-V).sqrt()/V
        K=-ratio*ry
        k=low((low(K)+high(K))/2)
        rho=mag(K-k)
        # Weighted orthogonal projection removes the mean of r.
        deltaD=high(mag(dy)*M0)
        errA=high(M0*(D1*rho**2+(k*deltaD)**2/t0).sqrt())
        boundA=min(A1,high(ratio*dist),high(mag(k)*size.sqrt()*M0+errA/D0.sqrt()))
        Ai=I.span(-boundA,boundA)
        if offset is not None:
            return offset(m,N,mean,delta,zeta,sub,M0,Yc,d,dy,ry,t0,t1,V,extra,
                          W0,O0,Ai,k,rho,deltaD,beta,log)
        spread=high(mag(1+b*dy+zeta*d*k)*M0+mag(zeta)*D1.sqrt()*errA)
        K0=(delta**2-V)/T**2
        eta=((1-2*mean)*b-d*K0)/(1-d/T)
        L=(1-2*Yc)*zeta-d*(2*(delta*zeta-V)/T+(zeta**2-V-extra)*Ai)
        residual=high(mag(-2*b+dy*(eta/T-K0)+k*L)*D1.sqrt()*M0+mag(L)*errA)
        psi=high(residual/beta)
        err=high(psi/D0.sqrt())
        bar=high(psi/t0.sqrt())
        minT=low(t0*(1+low(eta)-bar))
        floor=low(1+low(eta)-err)
        upper=high(1+high(eta)+err)
        if log is not None:log.append(('gradient',N,delta,M0,ry,spread,eta,psi,minT,floor))
        if not (minT>0 and floor>0):return None
        norm=high(psi/(minT*floor).sqrt())
        radius=high(err/(floor*minT.sqrt()))
        p=Yc+d*(b+Ai*zeta)
        return absorb(m,N,minT,high(D1*upper),low(D0*floor),high(W0/floor),
                      high(O0/floor),radius,norm,spread,low(p),high(p),log)
    def certify(N,delta,depth=0):
        ans=one(N,delta)
        if ans is not None:return ans
        if depth==6:return None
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
