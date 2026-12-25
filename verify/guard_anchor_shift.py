"""Residual cost after anchor exchanges. Exact arithmetic throughout."""
from anchor_rational import F,lo as down,hi as up,sqrt,root,spec
from guard_two_contrasts import CASES as cases
from collections import Counter
from functools import lru_cache
from pathlib import Path
from review_sign_verify import replay
import guard_anchor_water as water

CASES=tuple((F(a),F(b),k) for a,b,k in cases)
TILT=F('.85')


def coef(u,a):
    t=F(7,10)-u
    return a*t*t*(F(1,2)-3*t/4+t*t)


@lru_cache(None)
def table():
    ns=replay(Path(__file__).with_name('review_signs_128_v1.jsonl'),128)
    # Pad with zero weight, zero count signs between pairs and singletons.
    return tuple(min(ns[j] for j in range(i,129)) for i in range(1,129))


def max_h(l):
    assert 0<=l<129
    return F(table()[max(0,int(l)-1)])


half=F(1,2)
quarter=F(1,4)
Vmax=F('10.72')
f0=F('.21')


def parameters(R,end,p,c,drop):
    global Gmin,tmin,T,C,b,g,pi,beta,H,tau,sig,U,kap,e,defect,cut,fall,Utop,case,ell,rat0,Vmax,J0,Gplus
    assert R==12 and end==15 and 0<=drop<1
    T,C,H=p['T']*R**2,p['C']*R**2,p['H']*R
    global Scap,Gfloor,Tmax
    Scap=p['S'];Gfloor=p['floorG'];Tmax=p['tcap']
    global ChiHi,emin,etap
    ChiHi=1-p['T']*p['x']
    emin=p['kap']*p['H']*p['T']/((1-p['eta'])*(1-2*p['T']/end))
    etap=1-p['b']
    tmin=p['T']/end
    g,pi,beta,tau,sig=p['g'],p['pair'],p['beta'],p['tau'],p['sig']
    b,U,kap,e,defect=p['b'],p['U'],p['kap'],p['e'],p['defect']/R**2
    cut,fall=c,drop
    ell=p['ell']
    Utop=1-p['eta']
    Gplus=p['G'];Gmin=p['Gmin']
    J0=down((1-(p['z']/(2*R**2*b-p['z']))**2)/4)
    assert 0<Scap<=1 and 0<ChiHi<=1 and 0<emin and 0<etap
    assert 0<=Gmin<=g and J0>0
    rat0=(3-2*ell)/(1+2*ell)
    Vmax=up((F(3,2)-ell)**2/((1+2*ell)*J0))
    assert Vmax<T*b and 0<ell<half and 1-beta>F(4,R**2)
    assert (1-beta)*R*R>2 and R>=12
    assert g>0 and -g<=Gfloor<=g
    assert T*U>0 and b>0 and T-Utop*mass(1,e)>2*tau
    assert max(F(1,10),tau)*(1+sig)<F(1,2)
    assert defect<=F('.51')/144 and f0<=F('.21') and cut>=F('.12') and cut**2*(1-e*fall)>=F('.12')**2*(1-e*quarter)
    case=R

def peak(B):
    V=B+quarter-defect
    return up(((Vmax/root(b*T)+sqrt(Vmax-V))/(1-Vmax/(b*T)))**2)


def mass(B,y):
    return y/(cut**2*(1-fall*y))*min(1,B/(f0*f0))


def bound_cost(B0,B1,y0,y1,m0,m1,P):
    # Actual shift in units of U.
    sh=sqrt(m1*y1*B1/(T*P))
    c1=cut*(1-fall*y0)*sqrt(max(B1,f0*f0))
    c0=cut*(1-fall*y1)*root(max(B0,f0*f0))
    lo=max(0,c0/Utop-sh)
    hi=c1/U+sh
    lim=peak(B0)
    # Tangent comparison against every smaller uniform target. The
    # unknown r is H(H_eq-H)/B between zero and one half.
    def cost_at(a):
        cost=down(max(0,lo-B1/(2*T*U))**2/((a+lo)*(1+lo)))
        cost=cost*max(0,U**2*m0/B1-y1)
        k1=max(0,m0/B1-y1/U**2)/((a+c0/U)*(1+c0/U))
        k2=max(0,1-hi)/(a+hi)*P/(Utop*B1)
        if k1 and k2:cost=max(cost,k1*k2*c0*c0/(k1+k2))
        return down(cost)
    z=-1
    poolmax=0
    kmax=poolk=0
    validrho=[]
    A=0
    nu=(1-2*tmin)/(U*T)
    a0=half-tmin+(B1+quarter)/(2*U*T)
    a1=half-ell+(F(3,2)-ell)*sqrt(lim/(U*T))
    breaks=(0,1,3,6,12,22,36,56,84,120,160,208,256)
    for i,j in zip(breaks,breaks[1:]):
        r=F(256-i,512)
        a=up(min(a1,a0+sqrt(nu*(quarter+B1*F(j,256)))))
        c=up(((1+a)*r-y0-cost_at(a))*min(1,(a+hi)/(a+1)))
        c=min(c,e-y0,(1+a)*Scap*r-y0)
        # 1-F test at current a
        limF=(1+a)**2/(4*J0)*(1-(B0+quarter-defect)/435)
        if B0*max(0,1-c-y1)+quarter-defect>limF: continue
        if c>=0 and (1+a)*Scap*r>=y0:
            validrho.append((a,(1+a)*Scap,r))
            poolk=max(poolk,(1+a)*Scap*r)
            kmax=max(kmax,(1+a)*Scap)
            poolmax=max(poolmax,(1+a)*r)
            z=max(z,c)
            A=max(A,a)
    if z<0:return None
    assert poolk>=y0 and A>0 and kmax-A<=1
    z=min(z,e-y0)
    # Lower bound on the very same heterogeneity used in peak(B0).
    k=rat0-(1+rat0)*(y1+z)
    low_d=rat0*(quarter-defect)+min(k*B0,k*B1)
    if low_d>lim:return None
    a=Utop*(A+sh)+c1
    t=min(tau,Tmax,up(a/(kap*H+2*a)))
    # If a signed outlier is negative, it has a higher Jensen cost.
    neg=m1
    vtop=B1/(2*T*U)
    # Bound the centre from below using the signed numerator.
    eimin=y0*B0*P/(T*Utop**2)
    loss=max(0,poolmax-y0)
    miss=sqrt(B1*loss*m1)*(1+A)/(2*U)
    assert 0<=vtop<1
    dneg=min(sh,max(0,vtop*m1+miss-eimin)*Utop/(P*(1-vtop)))
    old_lo=lo
    lo=max(0,c0/Utop-dneg) if c0>sh*Utop else old_lo
    gap=lo-vtop
    if lo>=A:neg=0
    elif gap>0:
        neg=min(neg,up(max(0,poolmax-y0)*B1*(A-lo)/(gap*gap*(1+lo)*U**2)))
        # Charge the negative points also for their excess over the base cost.
        ncost=gap**2*(1+lo)/(A-lo)
        common=max(0,old_lo-vtop)**2/((A+old_lo)*(1+old_lo))
        excess=ncost-common*max(0,1-lo*lo)
        if excess>0:
            pool=poolmax-y0-common*(U**2*m0/B1-y1)
            neg=min(neg,up(max(0,pool)*B1/(U**2*excess)))
        big=(c0/U)**2/((A+c0/U)*(1+c0/U))
        excess=ncost-big*max(0,1-lo*lo)
        if excess>0:
            k1=(m0/B1-y1/U**2)/((A+c0/U)*(1+c0/U))
            k2=max(0,1-hi)/(A+hi)*P/(Utop*B1)
            if k1>0 and k2>0:
                pool=poolmax-y0-k1*k2*c0*c0/(k1+k2)
                neg=min(neg,up(max(0,pool)*B1/(U**2*excess)))
    if lo<A and gap>0 and kmax>A-lo:
        neg=min(neg,up(max(0,poolk-y0)*B1*(A-lo)/(gap*gap*(kmax-A+lo)*U**2)))
    lo=old_lo

    # Separate the possible shifts by their signs, without assuming that
    # the individual point attaining an endpoint is of a given type.
    if c0>sh*Utop and m1>0:
        neg2=0
        z2=-1
        K=kmax
        pool=poolk
        j0=max(0,K-A)
        rhs=(pool-y0)*B1
        xi=max(0,K-A-hi)/(A+hi)
        for i,j in zip(range(-4,4),range(-3,5)):
            sl,shh=sh*Utop*F(i,4),sh*Utop*F(j,4)
            hp=c0-shh
            hn=c0+sl
            gap=max(0,hn-B1/(2*T))
            ncost=gap*gap*max(0,K-A+hn/Utop)/(A-hn/Utop) if hn/Utop<A else 0
            qlb=y0*B0/((A+1)*2*15**2)
            qlb=min(qlb,A*U,j0*U)
            pp=(hp+qlb)**2/((A+hp/U)*(j0+hp/U)) if j0>0 else 0
            sr=max(0,-shh)*P/Utop
            nmin=0
            if shh<=0 and m0>0:
                nmin=max((hp*m0+sr)/(hp+A*Utop),(hp*m0+sr)**2/(y1*B1+2*hp*sr+hp**2*m0))
            cap2=0
            for aa,kk,rr in validrho:
                if hn/Utop>=aa:continue
                nn=max(0,hn-rr*B1/T)**2*max(0,kk/(aa-hn/Utop)-1)
                cap2=max(cap2,min(neg,max(0,kk*rr-y0)*B1/nn) if nn else neg)
            cap=min(neg,cap2)
            if hn/Utop>=A:cap=0
            elif ncost>0:cap=min(cap,rhs/ncost)
            if nmin>cap:continue
            extra=ncost-pp*max(0,1-(hn/(Utop*j0))**2 if j0>0 else 1)
            dshift=max(0,-shh,sl-B1/(2*T))
            avail=rhs-xi*P*dshift**2/Utop-pp*(j0*j0*m0-y1*B1/U**2)
            if extra>0:cap=min(cap,avail/extra)
            if cap<nmin:continue
            left=avail-min(extra*nmin,extra*cap)
            if left<0:continue
            neg2=max(neg2,cap)
            z2=max(z2,1 if not B0 else left/((1+xi)*B0))
        if z2<0:return None
        z=min(z,z2)
        neg=min(neg,neg2)
    global newG,newH,newT
    ar=max(emin,root(4*J0*(B0*max(0,1-y1-z)+quarter-defect)/(1-(B0+quarter-defect)/435))-1)
    if ar>A:return None
    newT=max(T,down(4*ar*U/etap**2))
    newG=up(min(Gplus,etap*ChiHi/(ChiHi+ar),sqrt(Utop*ChiHi/newT)))
    newH=H
    newOp=min(g,up(newG*max(0,1-lo/ChiHi)))
    global wings
    wings=[]
    hn=max(0,c0-sh*Utop)
    for aa,kk,rr in validrho:
        rate=max(0,hn-rr*B1/T)**2*max(0,kk/(aa-hn/Utop)-1) if hn/Utop<aa else 99*B1
        wings.append((kk*rr-y0,rate/B1))
    # omega bounds |g_i| on the positive peeled coordinates.
    omega=min(g,max(-Gfloor,newOp))
    return up(z),t,sh,up(neg),omega,newOp


def scores(m,neg,omega,op,yb):
    lower_gap=max(0,-Gfloor)
    w=up((1-Gfloor)*Utop*m)
    wn=up(Utop*neg)
    wc=up((1+lower_gap)*Utop*(omega*m+(g-omega)*neg))
    a0=F(5,4)
    j=2
    dx=max(F(0),op-Gfloor)/j
    ends=[i*dx+min(op,Gfloor) for i in range(j+1)]
    def disc(weights):
        weights=list(map(abs,weights))
        t=sum(h*h for h in weights)
        if 2*w<t:return sqrt(2*w*t)+2*sum(weights)
        v=sqrt(2*w/t)
        return up(w/v+sum(max(2*h,h*h*v/2+a0*h) for h in weights))
    d0=min(disc([F(1)]*(j+2)),disc([F(1)]*(j+1))+max(2,sqrt(2*wn)+a0))
    dn=max(2,sqrt(2*wn)+a0)
    d1=max(disc([ends[0]]+ends[:-1]+[g]),disc(ends+[g]),
           disc(ends[1:]+[ends[-1],g]))+dx*w+max(0,2*(g-Gmin)-dx)*wn
    L=2*w+d0
    Ln=min(L,2*wn+dn)
    Lg=omega*L+(g-omega)*Ln
    ua=pi/(b*b)
    ub=min(ua,max((beta+g*op)/(b*(1-op)),beta+lower_gap**2,lower_gap*g/b,beta/b))
    act=up(min(min(pi*L,beta*L+g*Lg)/(b*b),ub*L+(ua-ub)*Ln))
    if L>=129:return None
    h=max_h(L)
    s0=(d0+h)*half
    s1=min(d1/2,wc+Lg/2)+(g+2*lower_gap)*h/2
    if w<=4:
        dsmall=max(2,sqrt(2*w)+a0)
        L0=2*w+dsmall
        if ua*L0<=1:
            # One unsplit activation box. Its total propensity is <= w.
            h0=max_h(L0)
            act=up(ua*L0)
            s0=(dsmall+h0)*half
            s1=g*(L0+h0)/2+lower_gap*w
        if w<=1:
            # A direct zero/one/two-point law on the exceptional set.
            act=F(0)
            s0=F(2)
            s1=2*g+lower_gap*w
    c=up(omega*m+(g-omega)*neg)
    e2=up(omega**2*m+(g*g-omega**2)*neg)
    e2=min(e2,up(op**2*m+(g**2-op**2)*neg+sig**2*yb/U**2))
    c=min(c,sqrt(e2*m),max(up(op*m+(g-op)*neg),up(sig*sqrt(m*yb)/U)))
    a=1-beta*m
    d=1-e2
    disc=a*d-beta*c*c
    if min(a,d,disc)<=0:return None
    Q=up((d*s0+c*s1)/(b*disc))
    W=up((beta*c*s0+a*s1)/(b*disc))
    if beta*m+e2>=1:return None
    return act,Q,W,sqrt(e2/(1-beta*m-e2))


def box(B0,B1,y0,y1,x0,x1,debug=False):
    M=up(x1*mass(B1,y1))
    m0=down(x0*mass(B0,y0))
    P=T-Utop*M
    if P<3:return 'P'
    res=bound_cost(B0,B1,y0,y1,m0,M,P)
    if res is None:return {}
    z,t,sh,neg,omega,op=res
    def run(neg,z):
        V=min(Vmax,B1+quarter)
        P=newT-Utop*M
        sh=sqrt(M*y1*B1/(newT*P))
        db=up(2*sh+M*V/(newT*P))
        dmin=down(2*root(m0*y0*B0/(newT*(newT-U*m0)))+m0*(B0+quarter-defect)/(newT*(newT-U*m0)))
        ratio=B1/(f0*f0)
        if B0*(1-y1)>defect+db/4:
            ratio=min(ratio,(1+db)/(1-y1-(defect+db/4)/B0))
        ratio=up(ratio)
        f=sqrt(max(f0*f0,(B1*(1-y0)-dmin/4)/(1+dmin)))
        rr=sqrt(min(V,(y1*B1+V*db)/(1+db)))
        sc=scores(M,neg,omega,op,y1*B1)
        if sc is None:return 'act'
        act,Q,W,v=sc
        if not debug and act>1:return 'act'
        G=up(min(g,newG+Utop*sh/newH))
        eps=up(beta*Q+G*W)
        epsA=up(beta*Q+sig*W)
        D=1-beta-2*G
        p=1-G
        if eps>=p:return 'eps'
        high=1+Utop*sh/H+eps
        Bstar=up(1+rr*v/H+V/(D*H*P**2))
        simple=1+(1+Utop*sh/H)/(D*P)
        tilt=TILT
        qmin=down(1-tilt*eps/p)
        big=up((1+W+high/(D*P))/(H*qmin))
        small=f0*big
        lower=1-(tilt-half)*(sqrt(V)+sqrt(M))/(2*p*P)
        assert D>0 and qmin>0 and lower>0
        b2=up(f*f/(H*H*qmin)*(simple**2+
                    (v+(sqrt(V)+sqrt(M))/(D*P**2))**2))
        Lam=up(max(f*big,(Bstar+sqrt(Bstar**2+4*b2*lower))/(2*lower)))

        skew=min(1,f*big)
        sd=up(1+f*(1+skew)+sqrt(quarter+f*f*skew**2+rr*rr))
        sd=min(sd,up(1+2*f+sqrt(V)))
        anchor=epsA+sd/C
        la=down(p-eps-sd/P)
        high=up(high+sd/P)
        if not debug and (anchor>1 or F(3,2)*tau*(1+sig+anchor)>1):return 'anchor'
        if la*P<=2:return 'k'
        if not debug and small>F('.35'):return 'small'
        K1=up((1-tilt*eps/p)/la)
        K2=up(max((1-tilt*eps/p)**2/la,1/(p-sd/P),
                  (1+eps/(2*p))**2/(p+eps-sd/P)))
        o=up(t/P)
        if 3*o>=1:return 'wt'
        a=up((Lam*K1+3*o*f/(D*H))*cut*(1-fall*y0)*sqrt(max(1,ratio))/(1-3*o))
        if 2*o*a>=1:return 'center'
        R=up((1+o)*a/(1-2*o*a))
        E=up(((Lam*sqrt(K2)+3*o*f*sqrt(high)/(D*H))/
               ((1-2*o)*(1-2*o*a)))**2*Utop*z*ratio)
        X=up(t*high)
        if R>=half or X>=half:return 'spread'
        de=1-X-(1-2*X)*R
        dp=1-X+(1-2*X)*R
        rho=X*(1+2*R)/(1+R)
        if de<=E or rho>=1:return 'energy'
        k=down(la*P)
        S=down(k*(1-X*(1+R)/(1-rho/k)))
        if S<F(10,7):return 'trace'
        dy=up((rho/(1-rho))**2)
        dz=up((R/de+R/dp)**2*de/(de-E)+dy/k)
        rat=min(max(dy*max(1,k0/k)/om,dz)/(4*coef(1/S,c)) for c,om,k0 in CASES)
        tb=k*(1-rho)
        if tb>5 and X*(1+R)/(1-rho/k)<=half:
            xn=(R/de)**2*de/(de-E)+dy/k
            xe=E/(de-E)
            uy=dy*max(1,40/k)
            rat=min(rat,max((F('1.4')+18/tb)*xn+F('.2')*xe,uy/(F('.16')*(1-5/tb))))
            for aa,bb,cc,dd,kk in ((F('1.3'),F('18.5'),5,F('.16'),40),
                    (F('1.25'),F('18.75'),7,F('.14'),40),
                    (F('1.55'),F('17.25'),4,F('.18'),40),
                    (F('1.7'),F('16.5'),7,F('.4'),10)):
                rat=min(rat,max((aa+bb/tb)*xn+cc*xe/tb,dy*max(1,kk/k)/(dd*(1-5/tb))))
        if not debug and rat>1:return 'precision'
        return dict(M=M,act=act,eps=eps,anchor=anchor,small=small,W=W,Lam=Lam,
                    R=R,X=X,energy=E/de,kdy=dy,dz=dz,ratio=rat,ik=1/k,iS=1/S)


    out=run(neg,z)
    if debug or isinstance(out,dict) or neg<=0 or z<=0 or y1-y0>F('.15'):return out
    maxima={}
    for i in range(5):
        n0=neg*i/5
        n1=neg*(i+1)/5
        z1=min(z,max(a-r*n0 for a,r in wings))
        if z1<0:break
        u=run(n1,z1)
        if not isinstance(u,dict):return u
        for k,w in u.items():maxima[k]=max(maxima.get(k,0),w)
    return maxima


def verify(maxdepth=54,limit=250000,quiet=False):
    assert __debug__
    Bmax=Vmax-quarter+defect
    todo=[((F(0),Bmax,F(0),e,F(0),F(1)),0)]
    vol=count=skips=depth=0
    maxima={}
    issues=Counter()
    while todo:
        b,n=todo.pop()
        l,h,a,c,x,y=b
        v=box(*b)
        if isinstance(v,dict):
            vol+=(h-l)*(c-a)*(y-x)
            count+=1
            depth=max(depth,n)
            if not v:skips+=1
            for k,val in v.items():
                maxima[k]=max(maxima.get(k,0),up(val))
            if not quiet and count%10000==0:
                print('progress',count,skips,depth,issues,flush=True)
            continue
        issues[v]+=1
        if n>=maxdepth or count>limit:
            z=box(*b,debug=True)
            if isinstance(z,dict):z={k:round(float(v),5)for k,v in z.items()}
            print('FAIL',case,cut,fall,v,tuple(round(float(i),6) for i in b),
                  n,count,issues,z,flush=True)
            return False
        scores=((h-l)/(h+F('.1')),3*(c-a),y-x)
        idx=2*max(range(3),key=scores.__getitem__)
        t=(b[idx]+b[idx+1])/2
        for fresh in ((b[idx],t),(t,b[idx+1])):
            todo.append((b[:idx]+fresh+b[idx+2:],n+1))
    assert vol==Bmax*e and type(vol) is F
    assert all(type(v) is F for v in maxima.values())
    print('PASS',case,cut,fall,'boxes',count,'excluded',skips,'depth',depth,'volume',vol,flush=True)
    if not quiet:
        for k,v in maxima.items():print(k,'<=',-((-v*10**6)//1),'/ 1000000')
    return count,skips,maxima


def sweep():
    R,end=12,15
    cut,drop=F('.156'),F('.29')
    zlist=list(map(F,['0','.24','.425','.57','.64','.695','.728']))
    assert zlist[-1]==spec(R)['z']
    total=skip=0
    print('exact engine',F.__module__,flush=True)
    table()
    for l,r in zip(zlist,zlist[1:]):
        width=F('.03') if l<F('.64') else F('.018') if l<F('.695') else F('.012')
        p=water.verify(R,end,l,r,width,True)
        parameters(R,end,p,cut,drop)
        data=verify()
        assert data
        total+=data[0]
        skip+=data[1]
    print('PASS sweep',R,end,cut,drop,'sectors',len(zlist)-1,'boxes',total,'excluded',skip,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Do not use -O")
    sweep()
