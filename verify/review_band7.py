"""Rational water profile for 7 <= d^(1/3) <= 8.

Only the necessary conditions after failure of the one-direction test
are enclosed. The subsequent affine moment construction is separate.
"""
from functools import lru_cache
from collections import Counter
from sys import argv
from anchor_rational import F,lo,hi,root,sqrt
from review_local_mass import exclude
from guard_spread_water import anchor

half=F(1,2)
quarter=F(1,4)
zmax=F('.823')
low0=F('.4')
minimum=set('T C U H b kap eta ell Gmin floorG'.split())
fields='T C U H b kap g pair tau sig defect e'.split()
caps0=dict(zip(fields,map(F,'.4 .14 .36 .295 .778 .54 .23 .067 .295 .23 .77 .95'.split()),strict=True))


@lru_cache(20000)
def branch(a,h,z):
    assert F(1,8)<=a<=h<=F(1,7) and 0<=z<=zmax
    y=F('.63')-F('.58')*a+z*(F('.121')-a/5)/(1-(F('.86')-F('1.6')*a)*z)
    y=F((1000*y+half)//1,1000)
    k=h*h/2
    l,r=y-k,y+k
    assert F('.53')<=l<=r<=F('.75')
    assert 49*l>3 and r*zmax<1 and 2*r*h<1
    A=1+a**3
    def rad(p):
        D=A-2*a*p
        return p*D*((1-a*p)*(1-z*p)+p*D*z*z*a*a/4)
    q=sqrt(rad(y))
    def major(p):
        return (p*p-a+p*z*a*(A-2*a*p)/2+(rad(p)+q*q)/(2*q))/(p-a*a)
    b2=-A*(a+z)-2*a+A*A*z*z*a*a/4
    b3=A*a*z+2*a*(a+z)-A*a**3*z*z
    b4=-2*a*a+a**4*z*z
    assert b3>=0>=b4
    curvature=2-2*z*a*a+(b2+3*b3*l+6*b4*r*r)/q
    return hi(max(major(l),major(r))+max(0,-curvature)*k*k/(2*(l-a*a)))


def preliminary():
    a,z,l,h=F(1,7),zmax,F('.53'),F('.75')
    assert -2*l+3*a*a<0 and 1-h*z-a*z*z/2>0
    assert a*sqrt(h*(1+h*z*z*a*a/4))<l*(1-h*a-z*a*a/2)
    emax=(h+z*a/2+sqrt((1+h*z*z*a*a/4)/l))/(1-a*a/l)
    assert -1+h*z/2+2*a*emax<0
    c=1/z
    onset=hi(c*sqrt(c)/2+3*c/14+F(12,5)*sqrt(c)/49+(2+20*sqrt(z)/7)/343)
    assert onset<1 and 7**3+1>9*3+10*9
    pts=[F(1,8)+F(i,56*32) for i in range(33)]
    eta=hi(max(h*branch(a,h,F(0)) for a,h in zip(pts,pts[1:])))
    E=branch(F(1,8),F(1,7),F(0))
    beta=z/49
    b=1-eta
    theta=eta/(1-beta)
    sig=eta/(1-2*theta)
    J=lo((1-(beta/(2*b-beta))**2)/4)
    assert E<2*(1-beta)
    assert b>F('.77') and theta<quarter and b>beta
    assert 4*theta*(1-theta)*(1+sig)<1 and beta+sig**2<b*b
    assert (eta+sig)**2<4*b*b*J
    print('PASS preliminary 7-8',dict(onset=onset,eta=eta,E=E,theta=hi(theta),
          split=hi(4*theta*(1-theta)*(1+sig)),J=J),flush=True)


def assess(a,h,x,z,l,r,need_anchor=False,minH=2,sharpen_u=False,fixed=None,mate=False):
    E=branch(a,h,x)
    mu=z*h*h
    u=1-mu
    if sharpen_u:
        # E0 >= u_actual*l, b <= 1-a*E0 and u_actual >= 1-mu*b.
        assert 0<1-a*mu*l<=1
        u=lo(u/(1-a*mu*l))
    if fixed is not None:
        n,lower,upper=fixed
        assert 0<lower<=upper<1 and n>2 and E>= (1-lower)/a
        u=max(u,lo(1-upper/n))
    b=1-h*E
    if fixed is not None:b=max(b,lower)
    kap=u-2*h*E
    assert 0<kap<b and b>mu
    J=lo((1-(mu/(2*b-mu))**2)/4)
    assert J>0
    if l>=E/u or l*x>=1:return {}
    r=min(r,E/u)
    if exclude(h,z,l,r,E,u,b,J):return {}
    if l<low0:return 'T'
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
    if B<=0 or chi0<=0:return 'chi'
    # Adaptive one-direction inequality (53), evaluated before count exchange.
    P=F(5,4)
    dual=F(0) if not mu else mu/b
    assert dual<F(2,5)
    c0=hi(F(4,3)+F(19,2)*dual*sqrt(sqrt(dual)))
    for i in range(3):
        L=lo(max(B/b,B/(cmax*w*w)))
        assert 0<L<=1
        sig0=lo(x*root(l*L*B/chi))
        Elow=lo(u*l+(1-2*h*r)*root(B*chi0/r))
        if fixed is not None:Elow=max(Elow,lo((1-upper)/h))
        if Elow>E or sig0>sigs:return {}
        bmax=1-a*Elow
        if fixed is not None:bmax=min(bmax,upper)
        if fixed is not None and bmax<b:return {}
        if i==2:break
        diff=max((E-sig0)**2,(sigs-Elow)**2)
        vmin=4*x*B/(E+sigs)**2
        cc=P+F(15,4)/(1+F(3,2)*vmin)
        d2=hi(h*h*(P*z+(c0*(E+sigs)**2+cc*diff)/(4*b))/(1+P*x*a*a/bmax))
        if d2>=b-B:break
        B=b-d2
        if cmax*w*w<=B:return {}
    dx=hi((1-L)*sqrt(chi/l)*(1-2*a*l)/(u+2*a*sig0))
    rmax=r+dx
    C=lo(min(l*(1-l*z),rmax*(1-rmax*z)))
    if C<=0:return 'C'
    sig=hi(h*sigs)
    tau=hi(h*(E+sigs)/(u+2*h*sigs))
    tau0=lo(a*(Elow+sig0)/(1+2*a*sig0))
    if sharpen_u:
        tau0=lo(a*(Elow+sig0)/(1-x*a*a*b+2*a*sig0))
    ell=tau0/3
    for _ in range(3):ell=lo(tau0*(1+2*ell)/(3-2*ell))
    peak=hi((F(3,2)-ell)**2/J)
    if l/h**2<=peak/b:return 'peak'
    V=hi(peak/(1+2*ell+peak*x*a*a/(bmax*chi)))
    U=lo(max(B*L*(1-z*dx/chi0)/(1+dx/l),b-V*h*h/C))
    if U<=0:return 'U'
    H=root(C*U)
    if H<=minH*h:return 'H'
    g=hi(max(sig,h*E))
    beta=hi(bmax*mu)
    pair=hi(beta+g*g)
    k0=lo(b*l+kap*l*l*a/(1-2*a*l)-h*h/2)
    if k0<=h*h:return 'k0'
    defect=hi(max(F(0),1/k0-(1-h*h/k0)*l*l/(1-2*a*l))/4)
    e=hi(max(F(3,4),(F(3,2)-ell)/2*(1+h*sqrt(F(3,4)/(U*l)))))
    val=dict(T=l,C=C,U=U,H=H,b=b,kap=kap,g=g,pair=pair,tau=tau,sig=sig,defect=defect,e=e,
             peak=peak,V=V,beta=beta,eta=lo(a*Elow),ell=ell,Tup=rmax,
             G=hi(h*sqrt(bmax*chi/l)),Gmin=lo(a*root(U*max(0,1-rmax*z)/rmax)))
    for name,q in caps0.items():
        if val[name]<q if name in minimum else val[name]>q:return name
    if need_anchor:
        kw={}
        if fixed is not None:kw.update(physical_floor=True,physical_n=n)
        if sharpen_u:
            # j additional high labels force >= j zeros in the padded low group.
            # The discarded reciprocal moment costs j*(eta+sigma)*q^2/kappa.
            fee=a**3*(Elow+sig0)*kap*l*l/(1-2*a*l)**2
            assert fee>0
            room=min(cmax*w*w,b)-B
            if room<=0:return {}
            if mate:
                assert fixed is not None
                kw['sign_room']=room
                if mate==2:kw['both_mates']=True
            kw['extra_high']=max(0,-((-room/fee)//1)-1)
            # 1-lambda <= 1-L-j*fee/bmax.  Keep the SAME upper
            # coefficient as in dx before subtracting the j term.
            kw['shrink']=lo(fee*sqrt(chi/l)*(1-2*a*l)/((u+2*a*sig0)*bmax*h*h))
        extra=anchor(a,h,x,z,E,b,sigs,sig0,Elow,bmax,rmax,tau0,U,g,l,V,H,kap,**kw)
        if extra is None:return 'anchor'
        val.update(extra)
    return val


def verify(R=7,end=8,left=0,right=zmax,width=None,detail=False,limit=200000):
    R,end,left,right=map(F,(R,end,left,right))
    assert 7<=R<end<=8 and 0<=left<right<=zmax
    if width is not None:
        width=F(width)
        assert width>0
    start,stop=1/end,1/R
    todo=[(start,stop,left,right,l,r,0) for l,r in ((F(0),low0),(low0,F(2)))]
    n=skip=depth=0
    volume=F(0)
    caps={}
    issues=Counter()
    while todo:
        a,h,x,z,l,r,d=todo.pop()
        size=(16*(h-a),z-x,(r-l if l>=low0 else F(0)))
        ans=assess(a,h,x,z,l,r,width is not None and max(size)<=width)
        if isinstance(ans,dict) and (not ans or width is None or max(size)<=width):
            n+=1
            skip+=int(not ans)
            volume+=(h-a)*(z-x)*(r-l)
            depth=max(depth,d)
            for k,v in ans.items():
                fun=min if k in minimum else max
                caps[k]=fun(caps.get(k,v),v)
            continue
        issues[ans if isinstance(ans,str) else 'width']+=1
        if d>=57 or n>limit:
            print('FAIL profile',ans if isinstance(ans,str) else 'width',
                  tuple(float(t) for t in (a,h,x,z,l,r)),d,n,issues,flush=True)
            return None
        idx=2*max(range(3),key=size.__getitem__)
        prev=(a,h,x,z,l,r)
        mid=(prev[idx]+prev[idx+1])/2
        for vals in [(prev[idx],mid),(mid,prev[idx+1])]:
            todo.append(prev[:idx]+vals+prev[idx+2:]+(d+1,))
    assert volume==(stop-start)*(right-left)*2
    print('PASS profile',R,end,left,right,width,'leaves',n,'excluded',skip,'depth',depth,
          'volume',volume,flush=True)
    if caps:
        caps.update(x=left,z=right,etaR=branch(start,stop,left),scale=F(7))
        assert all(hasattr(v,'numerator') and hasattr(v,'denominator') for v in caps.values())
        print('outward millionths',{k:int(v*10**6//1 if k in minimum else -((-v*10**6)//1))
                                    for k,v in caps.items()},flush=True)
    if detail:print(issues,flush=True)
    return caps


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    preliminary()
    if len(argv)>1 and argv[1]=='quick':raise SystemExit(0)
    assert verify(*argv[1:],detail=True) is not None
