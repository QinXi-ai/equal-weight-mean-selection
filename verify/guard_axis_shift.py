"""Axis rotation, joint regression bounds and profile feedback in 8 <= r <= 9."""
from anchor_rational import F,lo as down,hi as up,sqrt,root,spec
from guard_two_contrasts import CASES as cases
from collections import Counter
from functools import lru_cache
from pathlib import Path
from review_sign_verify import replay
import guard_spread_water as water

CASES=tuple((F(a),F(b),k) for a,b,k in cases)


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
f0=F('.19')


def parameters(R,end,p,c,drop):
    global Gmin,tmin,T,C,b,g,pi,beta,H,tau,sig,U,kap,e,defect,cut,fall,Utop,case,ell,rat0,Vmax,J0,Gplus
    assert 8<=R<end<=9 and 0<=drop<1 and p['scale']==8
    global top_total
    top_total=2*end**2
    T,C,H=p['T']*R**2,p['C']*R**2,p['H']*R
    global Scap,Gfloor,Tmax
    Scap=p['S'];Gfloor=p['floorG'];Tmax=p['tcap']
    global ChiHi,emin,etap,ChiLo,truT,etaR,stx,stz,chiN,ubT,ubU,ubH,ubC,ubG,ubChi
    etaR=p["etaR"]
    global tup,capBackup
    tup=p['Tup']*end**2
    ChiLo=max(0,1-p['Tup']*p['z'])
    stx=p["x"]
    stz=p["z"]
    truT=p["T"]
    chiN=(R,end)
    ubT,ubU,ubH,ubC,ubG,ubChi=T,p["U"],H,C,p["Gmin"],1-p["T"]*stx
    ChiHi=1-p['T']*p['x']
    emin=p['kap']*p['H']*p['T']/((1-p['eta'])*(1-2*p['T']/end))
    etap=1-p['b']
    tmin=p['T']/end
    g,pi,beta,tau,sig=p['g'],p['pair'],p['beta'],p['tau'],p['sig']
    b,U,kap,e,defect=p['b'],p['U'],p['kap'],p['e'],p['defect']/R**2
    g=max(etap,-Gfloor)
    pi=min(pi,beta+g*g)
    cut,fall=c,drop
    ell=p['ell']
    global down_top
    Utop=down_top=1-p['eta']
    Gplus=p['G'];Gmin=p['Gmin']
    J0=down((1-(p['z']/(2*R**2*b-p['z']))**2)/4)
    assert 0<Scap<=1 and 0<ChiHi<=1 and 0<emin and 0<etap
    assert 0<=Gmin<=g and J0>0
    rat0=(3-2*ell)/(1+2*ell)
    Vmax=up((F(3,2)-ell)**2/((1+2*ell)*J0))
    assert Vmax<T*b and 0<ell<half and 1-beta>F(4,R**2)
    assert (1-beta)*R*R>2 and R>=8
    assert g>0 and -g<=Gfloor<=g
    assert etap<half and g>=etap and Utop<=1 and 1-beta>2*g
    assert T*U>0 and b>0
    q=etaR**2/(U*stx)
    au=(sqrt(1+q)-1)/2
    e=min(e,up((1+au)*Scap/2))
    assert T-Utop*mass(1,e)>2*tau,(T,Utop,e,cut,tau)
    assert max(F(1,10),tau)*(1+sig)<F(1,2)
    minimum=F('.15')
    assert defect<=F('.68')/64 and f0==F('.19') and cut>=minimum
    assert cut**2*(1-e*fall)>=minimum**2*(1-e*quarter)
    assert stx>=F('.5') and ChiLo>0
    assert F('.18')<=f0<=F('.215') and f0+(quarter-f0)*F('.64')**2<=F('.215')
    assert 2*etaR<R*(1-beta) and Vmax-quarter+defect<=F('10.5')
    case=R
    capBackup=ChiLo,Gplus,sig,tup,Tmax,Scap,Gfloor,emin

def peak(B):
    V=B+quarter-defect
    return up(((Vmax/root(b*T)+sqrt(Vmax-V))/(1-Vmax/(b*T)))**2)


def mass(B,y):
    return y/(cut**2*(1-fall*y))*min(1,B/(f0*f0))



def geometry_slices(B0,B1,y0):
    """Outer boxes for (chi, a) from the adaptive one-direction test."""
    Rb,Re=chiN
    assert 0<stx<=stz
    Td=b*Rb**2/stz
    assert Td>=F(5,2)
    c0=up(F(4,3)+F(19,2)/(Td*root(root(Td))))
    scale=1+F(5,4)*stx/(down_top*Re**2)
    amin=max(emin,2*y0/Scap-1)
    v0=B0+quarter-defect
    global feed
    feed=[]
    cells=[]
    num=10
    for i in range(num):
        p0=ChiLo+(ChiHi-ChiLo)*i/num
        p1=ChiLo+(ChiHi-ChiLo)*(i+1)/num
        tl=max(tmin*Re,(1-p1)/stz)
        tr=min(tup/Re**2,(1-p0)/stx)
        if tr<tl:continue
        t=min(tr,max(tl,1/(2*stx)))
        cl=max(tl*p0,min(tl*(1-tl*stz),tr*(1-tr*stz)),C/Re**2)
        cu=min(tr*p1,t*(1-t*stx))
        tm=max(T,tl*Rb**2)
        if cl>cu or tr*Re**2<tm:continue
        vr=1-v0/(down_top*cu*Re**2)
        ul=max(U,b-(B1+quarter-defect)/max(C,cl*Rb**2))
        ub=min(Utop,down_top*vr)
        if ub<ul:continue
        assert 2*tr<Rb
        kl=kap*tl*root(cl/ub)/(1-2*tl/Re)
        ku=(2*down_top-1-b*stx/(Re**2))*tr*sqrt(cu/ul)/(1-2*tr/Rb)
        au=etaR*sqrt(cu/ul)-p0
        cc=F(5,4)+F(15,4)/(1+F(3,2)*p0)
        # Moving vr up keeps the test sufficient and gives separate convexity.
        vcoef=max(vr,F(5,4)/cc)/4
        hmin=root(max(C,cl*Rb**2)*ul)
        Gmin1=root(ul*p0/tr)/Re
        Gmax1=min(etap,sqrt(ub*p1/tl)/Rb)
        sigmax=min(sig,stz*sqrt(ub*tr/p0)/Rb)
        # The profile's average h(t)/t equals H/T + q/H.
        Elow=max(Rb*(1-down_top),(1-beta)*tl+(1-2*tr/Rb)*root(ul*p0/tr))
        Ehigh=min(etaR,tr+(1-2*tl/Re)*sqrt(ub*p1/tl)*(1+B1/(2*hmin**2)))
        if Elow>Ehigh:continue
        au=min(au,Ehigh*sqrt(cu/ul)-p0)
        bl=max(b,1-Ehigh/Rb)
        bu=min(down_top,1-Elow/Re)
        ul=max(ul,bl-(B1+quarter-defect)/max(C,cl*Rb**2))
        ub=min(ub,bu-v0/(cu*Re**2))
        if ul>ub:continue
        kl=max(kl,(2*bl-1-beta)*tl*root(cl/ub)/(1-2*tl/Re))
        ku=min(ku,(2*bu-1-b*stx/(Re**2))*tr*sqrt(cu/ul)/(1-2*tr/Rb))
        # Uniform profile variance lower bound
        w=max(0,Ehigh-(1-beta)*tl)/(1-2*tl/Rb)
        ve=max(quarter-defect,tm*(bl*p0-tr*w*w))
        info=(tl,tr,cl,cu,p0,p1,ul,ub,hmin,Gmin1,Gmax1,sigmax,ve)
        cells.append((p0,p1,kl,B0/(tr*Re**2*ub),ku,B1/(tm*ul),au,cc,vcoef,info))
    def feasible(a,r,rmin,need):
        am=max(amin,root(4*J0*need/(1-v0/top_total))-1)
        pp=[]
        for p0,p1,kl,vl,ku,vu,au,cc,vc,info in cells:
            l=max(am,kl+rmin*vl)
            h=min(a,au,ku+r*vu)
            if l>h:continue
            aa0=min(h,max(1,l))
            veff=p0+(1-p0)*((1-aa0)/(1+aa0))**2
            cc=F(5,4)+F(15,4)/(1+F(3,2)*veff)
            vc=max(vc,F(5,4)/(4*cc))
            if info[-1]>quarter-defect+B1*(1-2*rmin):continue
            def fun(aa,p):
                return vc*c0*(1+aa)**2+vc*cc*(2*p+aa-1)**2+F(5,4)*p*(1-p)
            if max(fun(aa,ppp) for ppp in (p0,p1) for aa in (l,h))>=need*scale:
                pp.append(h)
                feed.append(info+(l,h))
        return max(pp) if pp else 0
    return feasible

def bound_cost(B0,B1,y0,y1,m0,m1,P):
    # Actual shift in units of U.
    sh=sqrt(m1*y1*B1/(T*P))
    c1=cut*(1-fall*y0)*sqrt(max(B1,f0*f0))
    c0=cut*(1-fall*y1)*root(max(B0,f0*f0))
    lo=max(0,c0/Utop-sh)
    hi=c1/U+sh
    lim=peak(B0)
    feasible=geometry_slices(B0,B1,y0)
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
        vj=F(256-j,512)*B0/(tup*Utop)
        uj=max(0,Scap-(1-Scap)*emin)
        assert uj>0
        c=min(c,(1+a)*Scap*r*uj/(uj+vj)-y0)
        # 1-F test at current a
        limF=(1+a)**2/(4*J0)*(1-(B0+quarter-defect)/top_total)
        need=B0*max(0,1-c-y1)+quarter-defect
        if need>limF or c<0:continue
        a=feasible(a,r,F(256-j,512),need)
        if not a:continue
        c=min(c,(1+a)*Scap*r*uj/(uj+vj)-y0)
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

    global centres
    centres=None
    # Separate the possible shifts by their signs, without assuming that
    # the individual point attaining an endpoint is of a given type.
    if c0>sh*Utop and m1>0:
        centres=[]
        neg2=0
        z2=-1
        K=kmax
        pool=poolk
        j0=max(0,K-A)
        rhs=(pool-y0)*B1
        xi=max(0,K-A-hi)/(A+hi)
        steps=10
        for i in range(-steps,steps):
            sl,shh=sh*Utop*F(i,steps),sh*Utop*F(i+1,steps)
            hp=c0-shh
            hn=c0+sl
            gap=max(0,hn-B1/(2*T))
            ncost=gap*gap*max(0,K-A+hn/Utop)/(A-hn/Utop) if hn/Utop<A else 0
            qlb=y0*B0/((A+1)*top_total)
            qlb=min(qlb,A*U,j0*U)
            pp=(hp+qlb)**2/((A+hp/U)*(j0+hp/U)) if j0>0 else 0
            sr=max(0,-shh)*P/Utop
            nmin=0
            if shh<=0 and m0>0:
                # sum_I w_i(Y_i+s)=(T/U)s and the second moment is yB+(T/U)s^2.
                s0=-shh
                ls=T/Utop
                assert ls>m0
                nmin=max((hp*m0+sr)/(hp+A*Utop),(hp*m0+sr)**2/(y1*B1+2*hp*sr+hp**2*m0),
                        (c0*m0+ls*s0)**2/(y1*B1+ls*s0*(s0+2*c0)+c0*c0*m0))
            cap2=0
            for aa,kk,rr in validrho:
                if hn/Utop>=aa:continue
                nn=max(0,hn-rr*B1/T)**2*max(0,kk/(aa-hn/Utop)-1)
                cap2=max(cap2,min(neg,max(0,kk*rr-y0)*B1/nn) if nn else neg)
            cap=min(neg,cap2)
            if hn/Utop>=A:cap=0
            elif ncost>0:cap=min(cap,rhs/ncost)
            if nmin>cap:continue
            extra=ncost-pp*max(0,j0*j0-(hn/Utop)**2)
            dshift=max(0,-shh,sl-B1/(2*T))
            avail=rhs-xi*P*dshift**2/Utop-pp*(j0*j0*m0-max(0,y1*B1-P*max(0,-shh,sl)**2/Utop)/U**2)
            if extra>0:cap=min(cap,avail/extra)
            if cap<nmin:continue
            left=avail-min(extra*nmin,extra*cap)
            if left<0:continue
            centres.append((nmin,cap,extra,avail,(1+xi)*B0))
            neg2=max(neg2,cap)
            z2=max(z2,1 if not B0 else left/((1+xi)*B0))
        if z2<0:return None
        z=min(z,z2)
        neg=min(neg,neg2)
    global newG,newH,newT,nexar
    nexar=0
    ar=max(emin,2*y0/Scap-1,root(4*J0*(B0*max(0,1-y1-z)+quarter-defect)/(1-(B0+quarter-defect)/top_total))-1)
    if ar>A:return None
    nexar=ar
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


def signedscore(m,neg,omega,op,yb):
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
        if not t:return F(0)
        if 2*w<t:return sqrt(2*w*t)+2*sum(weights)
        v=sqrt(2*w/t)
        return up(w/v+sum(max(2*h,h*h*v/2+a0*h) for h in weights))
    d0=min(disc([F(1)]*(j+2)),disc([F(1)]*(j+1))+max(2,sqrt(2*wn)+a0))
    dn=max(2,sqrt(2*wn)+a0)
    d1=max(disc([ends[0]]+ends[:-1]+[g]),disc(ends+[g]),
           disc(ends[1:]+[ends[-1],g]))+dx*w+max(0,2*(g-Gmin)-dx)*wn
    d0=min(d0,disc([F(1)]*(j+1))+dn)
    d1=min(d1,max(disc([ends[0]]+ends[:-1]),disc(ends),
           disc(ends[1:]+[ends[-1]]))+g*dn+dx*w+max(0,2*(g-Gmin)-dx)*wn)
    L=2*w+d0
    Ln=min(L,2*wn+dn)
    Lg=omega*L+(g-omega)*Ln
    ua=pi/(b*b)
    ub=min(ua,max((beta+g*op)/(b*(1-op)),beta+lower_gap**2,lower_gap*g/b,beta/b))
    act=up(min(min(pi*L,beta*L+g*Lg)/(b*b),ub*L+(ua-ub)*Ln))
    if L>=129:return None
    h=max_h(L)
    s0=(d0+h)*half
    s1=min(d1/2,wc+Lg/2)+min((g+2*lower_gap)*h,(op+2*lower_gap)*h+(g-op)*Ln)/2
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


def latentscore(m,neg,omega,op,yb,G,GL,f):
    lower_gap=max(0,-Gfloor)
    w=up((1-Gfloor)*Utop*m)
    wn=up(Utop*neg)
    c=up(omega*m+(g-omega)*neg)
    e2=up(omega**2*m+(g*g-omega**2)*neg)
    e2=min(e2,up(op**2*m+(g**2-op**2)*neg+sig**2*yb/U**2))
    c=min(c,sqrt(e2*m),max(up(op*m+(g-op)*neg),up(sig*sqrt(m*yb)/U)))
    a=1-beta*m
    d=1-e2
    disc=a*d-beta*c*c
    if min(a,d,disc)<=0:return None
    if beta*m+e2>=1:return None
    pmax=up((1-Gfloor)*Tmax)
    R2=up(pi/b**2+beta+lower_gap**2)
    R=sqrt(R2)
    if R>1:return None
    gmin=Gfloor
    best=None
    out=None
    v=sqrt(e2/(1-beta*m-e2))
    def save(act,s0,s1,ht=None,D=None):
        nonlocal best,out
        Q=up((d*s0+c*s1)/(b*disc))
        W=up((beta*c*s0+a*s1)/(b*disc))
        E=up(beta*Q+G*W)
        EA=up(beta*Q+sig*W)
        if ht is not None:
            cn=min(c,max(0,-gmin)*m)
            def bound(r,s):
                x=r+gmin*s
                y=r+g*s
                return min(abs(r)*s0+abs(s)*s1,max(abs(y)*D+abs(y*ht-x)*lomass,abs(x)*D/ht+abs(y-x/ht)*upmass))
            def rect(r,R,s,S):
                return up(max(bound(a0,b0) for a0 in (r,R) for b0 in (s,S))/(b*disc))
            Q=rect(0,d,-cn,c)
            W=rect(-beta*cn,beta*c,0,a)
            gn=max(0,-GL)
            ep1=rect(-beta*max(gn*c,G*cn),beta*(d+G*c),-beta*cn-gn*a,beta*c+G*a)
            ep2=rect(-sig*beta*c,beta*(d+sig*cn),-beta*cn-sig*a,beta*c)
            E=up(min(E,ep1,beta*Q+G*W))
            EA=up(min(EA,ep2,beta*Q+sig*W))
        score=max(E*2,EA*F('1.35'))+f*(1+W)/(1-F('.92')*E/(1-G)) if F('.92')*E<1-G else F(100000)
        score=max(score,EA*3)
        if best is None or score<best:
            best=score
            out=act,Q,W,v,E,EA,score
    if w<=1:
        save(F(0),F(2),2*g+lower_gap*w)
        return out
    assert m>0 and g>gmin
    disp=sqrt(yb/m)/H
    opc=max(op,gmin)
    top=min(g,max(gmin,newG)+disp,opc+(g-opc)*neg/m)
    bot=max(gmin,Gmin-disp)
    # Shape bounds for sum of distances to the two endpoints.
    upmass=up(w*max(0,top-gmin)/(g-gmin))
    lomass=up(w*max(0,g-bot)/(g-gmin))
    for h in (F(i,20) for i in range(3,21)):
        if h*g<gmin:continue
        wt=up(min(w,h*w+(1-h)*upmass))
        at=(1-h)/(g-gmin)
        if not at:pwt=pmax
        else:
            t=min(Tmax,1/(2*kap*at))
            pwt=min(pmax,up((1-gmin)*max(0,t*(1-kap*at*t))))
        ceiling=h*(1-pmax)
        R2i=R2
        # Orthogonal projection onto the top direction and an orthogonal ray.
        if beta>0 and g*gmin+b*stx/chiN[1]**2>=0:
            sa=h-gmin*at
            ma=beta*m*sa+(beta*at+g*sa)*c+at*g*e2
            ma=Utop*ma/b
            # max c_i (g-g_i).
            mb=Utop*beta*(g-gmin)**2*m/((1-gmin)*(beta+g*g))
            mb*=h if h>=half else 1/(4*(1-h))
            ak=(beta+g*g)/b**2
            bk=beta*(g-gmin)**2/((1-gmin)**2*(beta+g*g))
            ma=min(ma,ak*wt)
            mb=min(mb,bk*wt)
            # Only a candidate for finding rho. Check actual probabilities below.
            R2i=min(R2i,(max(ma,ak)+max(mb,bk))/wt)
        if R*wt<=ceiling:rho=F(0)
        else:
            if max(2*pwt,R2i*wt+pwt)>ceiling:continue
            rt=root(max(0,1-R2i-pwt/wt))
            rho=min(ceiling,up(max(2*pwt,2*(R2i*wt+pwt)/(1+rt))))
            if R2i*wt+pwt+rho*rho/(4*wt)>rho:continue
            assert 2*pwt<=rho<=ceiling
            if R2i<R2:
                def prob(a0,z0):
                    assert a0>0 and z0>0
                    return max(a0,min(a0*wt*wt/(rho*rho),(z0+a0*rho*rho/(4*z0))/(rho-pwt)))
                pa=prob(ak,ma)
                pb=prob(bk,mb)
                if pa+pb>1:
                    rho=ceiling
                    if prob(ak,ma)+prob(bk,mb)>1:continue
        d0=max(3,sqrt(wt+rho)+F(5,4))+rho
        s0=max((d0+(1-h)*upmass)/h,min(w,d0+(1-h)*lomass))
        s1=max(g*d0+(h*g-gmin)*lomass,abs(gmin)*d0/h+(g-gmin/h)*upmass)
        save(rho,s0,s1,h,d0)
    return out


def scores(m,neg,omega,op,yb,G,GL,f):
    v=signedscore(m,neg,omega,op,yb)
    w=latentscore(m,neg,omega,op,yb,G,GL,f)
    if not v or v[0]>1:return w
    act,Q,W,vi=v
    E=beta*Q+G*W
    EA=beta*Q+sig*W
    score=max(E*2,EA*F('1.35'))+f*(1+W)/(1-F('.92')*E/(1-G)) if F('.92')*E<1-G else F(100000)
    score=max(score,EA*3)
    if w is None or w[-1]>score:return act,Q,W,vi,E,EA,score
    return w


def box(B0,B1,y0,y1,x0,x1,debug=False):
    global T,U,H,C,Gmin,ChiHi,tmin
    global ChiLo,Gplus,sig,tup,Tmax,Scap,Gfloor,emin
    ChiLo,Gplus,sig,tup,Tmax,Scap,Gfloor,emin=capBackup
    T,U,H,C,Gmin,ChiHi=ubT,ubU,ubH,ubC,ubG,ubChi
    global Utop
    Utop=down_top-(B0+quarter-defect)/tup
    M=up(x1*mass(B1,y1))
    m0=down(x0*mass(B0,y0))
    Rb,Re=chiN
    tb=truT
    tmin=tb/Re
    for turn in range(3):
        P=T-Utop*M
        if P<3:return 'P'
        res=bound_cost(B0,B1,y0,y1,m0,M,P)
        if res is None:return {}
        if turn==2:break
        boxlow=lambda i:min(rrr[i] for rrr in feed)
        boxup=lambda i:max(rrr[i] for rrr in feed)
        tb=max(tb,boxlow(0))
        tup=min(tup,boxup(1)*Re**2)
        C=max(C,boxlow(2)*Rb**2)
        ChiLo=max(ChiLo,boxlow(4))
        ChiHi=min(ChiHi,boxup(5))
        Utop=min(Utop,boxup(7))
        H=max(H,boxlow(8))
        Gmin=max(Gmin,boxlow(9))
        Gplus=min(Gplus,boxup(10))
        sig=min(sig,boxup(11))
        emin=max(emin,boxlow(13))
        U=max(U,boxlow(6),down(b-(B1+quarter-defect)/C))
        ar=nexar
        opt=min(ChiHi,max(ChiLo,ar))
        tw=down(U*(ar+opt)**2/opt)
        tb=max(tb,down(tw/etaR**2))
        T=max(T,down(tw/etap**2),tb*Rb**2)
        tmin=tb/Re
        if T>tup:return {}
        ChiHi=min(ChiHi,1-stx*tb)
        if ChiHi<=0 or ChiHi<ChiLo:return {}
        C=max(C,down(T*ChiLo))
        H=max(H,root(C*U),down(U*(ar+ChiLo)/etap))
        C=max(C,down(H*H/Utop))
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
        G=up(min(g,newG+Utop*sh/newH))
        GL=max(Gfloor,Gmin-Utop*sh/H)
        sc=scores(M,neg,omega,op,y1*B1,G,GL,f)
        if sc is None:return 'act'
        act,Q,W,v,eps,epsA,score=sc
        if not debug and act>1:return 'act'
        D=1-beta-2*G
        p=1-G
        if eps>=p:return 'eps'
        high=1-max(Gfloor,Gmin-Utop*sh/H)+eps
        Bstar=up(1+rr*v/H+V/(D*H*P**2))
        simple=1+(1+Utop*sh/H)/(D*P)
        tilt=F(".92")
        pos=F(".48")
        slope=F(".7") if B0*(1-y1)>defect+db/4+f0*f0*(1+db) else F(0)
        qmin=down(1-tilt*eps/p)
        big=up((1+W+high/(D*P))/(H*qmin))
        small=f0*big
        lower=1-(tilt-pos)*(sqrt(V)+sqrt(M))/(2*p*P)
        assert D>0 and qmin>0 and lower>0
        b2=up(f*f/(H*H*qmin)*(simple**2+
                    (v+(sqrt(V)+sqrt(M))/(D*P**2))**2))
        Lam=up(max(f*big,(Bstar+sqrt(Bstar**2+4*b2*lower))/(2*lower)))
        lam_min=1-(etap-min(0,max(Gfloor,Gmin-Utop*sh/H)))/(D*P)
        if slope:
            prod=tilt*v*(sqrt(V)+sqrt(M))/(p*P*qmin)
            slope_ok=(lam_min*(1-prod)>=slope*Lam*sqrt(Utop*newT*ChiHi)/(p*P*qmin))
            slope_ok=slope_ok and slope*V*big/(p*P)<=lam_min*(1-rr*v/H)
            if not slope_ok:slope=F(0)
        skew=min(1,f*(big+slope/(p*P*qmin)))
        sd=up(1+f*(1+skew)+sqrt(quarter+f*f*skew**2+rr*rr))
        sd=min(sd,up(1+2*f+sqrt(V)))
        anchor=epsA+sd/C
        la=down(p-eps-sd/P)
        high=up(high+sd/P)
        if not debug and (anchor>1 or F(3,2)*tau*(1+sig+anchor)>1):return 'anchor'
        if la*P<=2:return 'k'
        if not debug and not slope and small>F('.64'):return 'small'

        def K(l):
            u=l-p
            a=1+min((slope*u),tilt*u+(tilt-slope)*sd/P,pos*u+(slope-pos)*sd/P)/p
            if not slope:a=1+min(tilt*(u+sd/P),pos*(u+sd/P))/p
            assert a>0 and l>0
            return up(a/l),up(a*a/l)
        def slice0(la,high,K1,K2):
            o=up(t/P)
            if 3*o>=1:return 'wt'
            a=up((Lam*K1+3*o*f/(D*H))*cut*(1-fall*y0)*sqrt(max(1,ratio))/(1-3*o))
            if 2*o*a>=1:return 'center'
            R=up((1+o)*a/(1-2*o*a))
            E=up(((Lam*sqrt(K2)+3*o*f*sqrt(high)/(D*H))/
                   ((1-2*o)*(1-2*o*a)))**2*Utop*z*ratio)
            E=up(E*(1-1/(high*tup)))
            X=up(t*high)
            if R>=half or X>=half:return 'spread'
            de=1-X-(1-2*X)*R
            dp=1-X+(1-2*X)*R
            rho=X*(1+2*R)/(1+R)
            if de<=E or rho>=1:return 'energy'
            k=F(-((-la*P)//1))
            S=down(k*(1-X*(1+R)/(1-rho/k)))
            if S<F(10,7):return 'trace'
            dy=up((rho/(1-rho))**2)
            dz=up((R/de+R/dp)**2*de/(de-E)+dy/k)
            rat=min(max(dy*max(1,k0/k)/om,dz)/(4*coef(1/S,c)) for c,om,k0 in CASES)
            tb=k*(1-X)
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
            if tb>4 and X*(1+R)/(1-rho/k)<=half:
                xpos=((R/de+R/dp)/2)**2*de/(de-E)+dy/k
                mid=((R/de-R/dp)/2)**2*de/(de-E)
                xe=E/(de-E)
                for aa,bb,pp,cc,k0 in ((F(5,3),8,2,F(1,3),10),(F(9,5),7,2,F(9,20),10),
                        (F(3,2),F(43,5),F(9,5),F(1,5),12)):
                    val=(aa+bb/(tb*root(root(tb))))*xpos+5*mid+pp*xe/tb
                    rat=min(rat,max(val,dy*max(1,k0/k)/(cc*(1-4/tb))))
            if not debug and rat>1:return 'precision'
            return dict(M=M,act=act,eps=eps,anchor=anchor,small=small,W=W,Lam=Lam,
                        R=R,X=X,energy=E/de,kdy=dy,dz=dz,ratio=rat,ik=1/k,iS=1/S)


        per=[la]+[x for x in (p-sd/P,p+sd/P) if la<x<high]+[high]
        kk=list(map(K,per))
        assert la<high and min(kk)[0]>0
        ans=slice0(la,high,max(a for a,b in kk),max(b for a,b in kk))
        if isinstance(ans,dict) and (not debug or ans['ratio']<=1):return ans
        outs={}
        per=sorted(set(per+[(j+k)/2 for j,k in zip(per,per[1:])]))

        for lt,ht in zip(per,per[1:]):
            a0,b0=K(lt);a1,b1=K(ht)
            ans=slice0(lt,ht,max(a0,a1),max(b0,b1))
            if not isinstance(ans,dict):return ans
            for k,hk in ans.items():outs[k]=max(hk,outs.get(k,0))
        return outs

    out=run(neg,z)
    if debug or isinstance(out,dict) or neg<=0 or z<=0 or y1-y0>F('.15'):return out
    maxima={}
    for i in range(5):
        n0=neg*i/5
        n1=neg*(i+1)/5
        z1=min(z,max(a-r*n0 for a,r in wings))
        if z1<0:break
        if centres is not None:
            med=-1
            for start,stop,rate,avail,costden in centres:
                l=max(n0,start)
                h=min(n1,stop)
                if l>h:continue
                if costden==0:med=1
                else:med=max(med,(avail-min(rate*l,rate*h))/costden)
            if med<0:continue
            z1=min(z1,med)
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


def sector(R,end,left,right,width,cut,rate=F(".29"),limit=50000):
    assert __debug__
    R,end,left,right,width,cut,rate=map(F,(R,end,left,right,width,cut,rate))
    p=water.verify(R,end,left,right,width,True,scale=8)
    parameters(R,end,p,cut,rate)
    print("BEGIN axis",R,end,left,right,width,cut,rate,flush=True)
    data=verify(limit=limit)
    assert data is not False
    print("PASS axis",R,end,left,right,width,cut,rate,*data[:2],flush=True)
    return data


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    if len(sys.argv) not in (7,8):raise SystemExit('R end left right width cut [rate]')
    table()
    sector(*sys.argv[1:])
