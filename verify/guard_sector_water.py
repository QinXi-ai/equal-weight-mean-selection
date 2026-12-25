"""Exact parameter boxes on sectors of the budget ratio, after failure of the
one-contrast test.  Uses the derivations of review_local_mass.py.
"""
from fractions import Fraction as F
from collections import Counter
from review_local_mass import (branch, spec, preliminary, exclude, up as sqrt,
                               down as root, ceil as hi, floor as lo)
from guard_contrast import j as coeff

minima=set('T C H U b kap eta ell Gmin'.split())


def assess(a,h,x,z,l,r,low):
    """alpha=1/r in [a,h], z=N/n in [x,z], equal-profile T'/N in [l,r]."""
    E=branch(a,h,x)
    mu=z*h*h
    u=1-mu
    b=1-h*E
    assert 0<a<=h<=F(1,8) and b>mu and E<=F('1.90')
    kap=u-2*h*E
    assert kap>0
    J=lo(coeff(mu/(b-mu)))
    assert J>0
    if l>=E/u or l*x>=1:return {}
    r=min(r,E/u)
    if exclude(h,z,l,r,E,u,b,J):return {}
    if l<low:return None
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
    return dict(T=l,C=C,H=H,U=U,b=b,kap=kap,eta=lo(a*Elow),ell=ell,
                sig=sig,tau=tau,g=g,pair=pair,beta=beta,G=G,V=V,
                Gmin=lo(a*root(U*max(0,1-rmax*z)/rmax)))


def verify(R,end,left,right,width,detail=False):
    p=spec(R)
    low=p['T']
    assert 0<=left<right<=p['z'] and R<end
    todo=[(F(1,end),F(1,R),left,right,u,v,0) for u,v in ((F(0),low),(low,F(2)))]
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
    assert caps and volume==(F(1,R)-F(1,end))*(right-left)*2
    for k in ['T','C','H','U','b','kap']:caps[k]=max(caps[k],p[k])
    for k in ['g','sig','tau','pair']:caps[k]=min(caps[k],p[k])
    caps.update(z=right,e=p['e'],defect=p['defect'])
    if detail:
        print('PASS sector',R,end,left,right,width,n,skip,depth,volume)
        print({k:(v*10**6//1 if k in minima else -((-v*10**6)//1)) for k,v in caps.items()},flush=True)
    return caps
