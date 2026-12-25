"""Bound on the largest non-anchor target at a joint extremum."""
from anchor_rational import F,lo,hi,root,sqrt,spec
from review_local_mass import exclude, branch as branch_raw
from fractions import Fraction
from functools import lru_cache

minima=set('T C H U b kap eta ell Gmin floorG'.split())


@lru_cache(None)
def branch(a,h,x):
    def exact(q):return Fraction(int(q.numerator),int(q.denominator))
    return F(branch_raw(exact(a),exact(h),exact(x)))


def anchor(a,h,x,z,E,b,sigs,sig0,Elow,bmax,rmax,tau0,U,g,l,V,H,kap):
    """The numbers E, sigs and sig0 are on the scale r=d^(1/3)."""
    assert 0<a<=h and 0<z and 0<Elow<=E and b<=bmax and 0<=sig0<=sigs
    assert rmax*z<1 and 2*tau0<1 and z*h*h<b
    mu=z*h*h
    # (number of non-anchor high labels)/r
    st=min(sigs,b*z/E)
    count=hi((E+st)**2/(b*(1-mu/b)*(b+st**2/z)))
    km=2*bmax-1-x*a*a*b
    cap=hi(1/(2*b))
    assert 0<km<1 and cap<1
    # A is the largest target. The first pass uses the unweighted exchange.
    for _ in range(7):
        t2=rmax+h*count*cap
        if (1-z*t2)*2*b<=mu:break
        cap=min(cap,hi(1/(4*b-mu/(1-z*t2))))
        r0=z*sqrt(bmax*t2/(1-z*t2))
        assert 2*b>km*cap
        cap=min(cap,hi(h*(E+r0)/(2*b-km*cap)))
    # Then use a signed projection onto the two error coordinates.
    for _ in range(6):
        t2=rmax+h*count*cap
        if (1-z*t2)*2*b<=mu:break
        iq=mu/(1-z*t2)
        AS=z*sqrt(bmax*t2/(1-z*t2))
        D=2*b-km*cap-2*bmax*iq
        if D<=0:break
        ls,hs=F(0),cap
        for _ in range(7):
            e=(ls+hs)/2
            if e*D>=h*(E+AS*sqrt(max(0,1-4*b*e/(1+cap*iq)))):hs=e
            else:ls=e
        cap=min(cap,hi(hs))
    if cap>=tau0:return None
    # Only the anchor is high now. Bound x/(eta+sigma), with x the
    # largest non-anchor target.  sigma*sqrt(b/U)=sqrt(b*(1/A-1/n)).
    # At the maximum tail target use the average of exchange remainders.
    # s=(n-1)/d, base <= T/d, svr >= sum (t_i-T/d)^2/d.
    base=l*a
    svr=hi(h**4*(1-2*base)**2*V/(2*kap*H))
    iq=mu/(1-z*rmax)
    sp=h/x-a**3 if x>0 else 1
    sm=max(0,a/z-h**3)
    def extra(raw):
        left=max(raw,base)
        if left>cap or sp>=1:return 0
        dm=1-sm*(1-2*cap)-2*base
        if dm<=0:return 0
        def ev(t):
            return 2*base-(base*base+svr)/t-sp*t
        return 2*(1-cap)*kap*max(0,min(ev(left),ev(cap)))/dm
    AS=z*sqrt(bmax*rmax/(1-z*rmax))
    for _ in range(3):
        D=2*b-km*cap-2*bmax*iq
        ls,hs=F(0),cap
        for _ in range(7):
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
    # beta+g_i*g_j is then nonnegative on the entire box.
    if -g*floorG>x*a*a*b:return None
    return dict(S=S,floorG=floorG,tcap=cap,Tup=rmax)


def assess(a,h,x,z,l,r,low):
    """alpha=1/r in [a,h], z=N/n in [x,z], equal-profile T'/N in [l,r]."""
    E=branch(a,h,x)
    mu=z*h*h
    u=1-mu
    b=1-h*E
    assert 0<a<=h<=F(1,8) and b>mu and E<=F('1.90')
    kap=u-2*h*E
    assert kap>0
    J=lo((1-(mu/(2*b-mu))**2)/4)
    assert J>0
    if l>=E/u or l*x>=1:return {}
    r=min(r,E/u)
    if exclude(h,z,l,r,E,u,b,J):return {}
    if l<low:return None
    assert 1>2*h*r
    chi=1-l*x
    chi0=1-r*z
    arg=r if x==0 else max(l,min(r,1/(2*x)))
    cmax=arg*(1-arg*x)
    w=E
    if l*z<1:w=min(w,(E-u*l)/(1-l*z))
    w=hi(w/(1-2*h*r))
    sigs=hi(w*min(1,r*z))
    if chi0>0:sigs=min(sigs,hi(z*sqrt(r/chi0)))
    B=b-hi(h*h*(E+sigs)**2/(4*b*J))
    if cmax*w*w<=B:return {}
    if B<=0 or chi0<=0:return None
    L=lo(max(B/b,B/(cmax*w*w)))
    assert 0<L<=1
    sig0=lo(x*root(l*L*B/chi))
    Elow=lo(u*l+(1-2*h*r)*root(B*chi0/r))
    bmax=1-a*Elow
    dx=hi((1-L)*sqrt(chi/l)*(1-2*a*l)/(u+2*a*sig0))
    rmax=r+dx
    C=lo(min(l*(1-l*z),rmax*(1-rmax*z)))
    if C<=0:return None
    sig=hi(h*sigs)
    tau=hi(h*(E+sigs)/(u+2*h*sigs))
    tau0=lo(a*(Elow+sig0)/(1+2*a*sig0))
    # invert tau=ell*(3-2ell)/(1+2ell) by monotone iteration
    ell=tau0/3
    for _ in range(3):ell=lo(tau0*(1+2*ell)/(3-2*ell))
    peak=hi((F(3,2)-ell)**2/J)
    assert l/h**2>peak/b
    V=hi(peak/(1+2*ell+peak*x*a*a/(bmax*chi)))
    U=lo(max(B*L*(1-z*dx/chi0)/(1+dx/l),b-V*h*h/C))
    if U<=0:return None
    H=root(C*U)
    g=hi(max(sig,h*E))
    beta=hi(bmax*mu)
    pair=hi(beta+g*g)
    G=hi(h*sqrt(bmax*chi/l))
    extra=anchor(a,h,x,z,E,b,sigs,sig0,Elow,bmax,rmax,tau0,U,g,l,V,H,kap)
    if extra is None:return None
    return dict(**extra,T=l,C=C,H=H,U=U,b=b,kap=kap,eta=lo(a*Elow),ell=ell,
                sig=sig,tau=tau,g=g,pair=pair,beta=beta,G=G,V=V,
                Gmin=lo(a*root(U*max(0,1-rmax*z)/rmax)))


def verify(R,end,left,right,width,detail=False,scale=None):
    if scale is None:scale=R
    assert scale<=R
    p=spec(scale)
    assert 8<=scale<=R<end and R**2>=12*p['z'] and width>0
    low=p['T']
    assert 0<=left<right<=p['z'] and R<end
    todo=[((F(1)/end),(F(1)/R),left,right,u,v,0) for u,v in ((F(0),low),(low,F(2)))]
    n=skip=depth=volume=0
    caps={}
    while todo:
        a,h,x,z,l,r,d=todo.pop()
        size=(16*(h-a),z-x,(r-l if l>=low else 0))
        outcome=assess(a,h,x,z,l,r,low)
        if outcome=={} or outcome is not None and max(size)<=width:
            if not outcome:skip+=1
            n+=1
            depth=max(depth,d)
            volume+=(h-a)*(z-x)*(r-l)
            for k,w in outcome.items():
                fun=min if k in minima else max
                caps[k]=fun(caps.get(k,w),w)
            continue
        assert d<54, (R,end,left,right,a,h,x,z,l,r)
        j=2*max(range(3),key=size.__getitem__)
        prev=(a,h,x,z,l,r)
        mid=(prev[j]+prev[j+1])/2
        for vals in [(prev[j],mid),(mid,prev[j+1])]:
            todo.append(prev[:j]+vals+prev[j+2:]+(d+1,))
    assert caps and volume==((F(1)/R)-(F(1)/end))*(right-left)*2
    for k in ['T','C','H','U','b','kap']:caps[k]=max(caps[k],p[k])
    for k in ['g','sig','tau','pair']:caps[k]=min(caps[k],p[k])
    caps.update(x=left,z=right,e=p['e'],defect=p['defect'],etaR=branch(F(1)/end,F(1)/R,left),scale=F(scale))
    if detail:
        print('PASS sector',R,end,left,right,width,n,skip,depth,volume)
        print({k:(v*10**6//1 if k in minima else -((-v*10**6)//1)) for k,v in caps.items()},flush=True)
    return caps
