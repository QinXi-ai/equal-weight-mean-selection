"""R8 profile feedback specialized at z_min=0.

Here t(1-t*z_min) is increasing, and z_min gives no upper bound on t.
Thus tr=Tup/R_end**2 and the maximum is attained at tr.
"""
import guard_axis_shift as g
from anchor_rational import F,root,sqrt,hi as up
from sys import argv


def geometry_slices(B0,B1,y0):
    """Outer boxes for (chi, a) from the adaptive one-direction test."""
    from guard_axis_shift import (chiN, stx, stz, b, down_top, emin, Scap, quarter, defect,
                                 ChiLo, ChiHi, tmin, tup, C, T, U, Utop, kap, etaR,
                                 etap, sig, beta, J0, top_total)
    Rb,Re=chiN
    assert stx==0<stz
    Td=b*Rb**2/stz
    assert Td>=F(5,2)
    c0=up(F(4,3)+F(19,2)/(Td*root(root(Td))))
    scale=1+F(5,4)*stx/(down_top*Re**2)
    amin=max(emin,2*y0/Scap-1)
    v0=B0+quarter-defect
    g.feed=[]
    cells=[]
    num=10
    for i in range(num):
        p0=ChiLo+(ChiHi-ChiLo)*i/num
        p1=ChiLo+(ChiHi-ChiLo)*(i+1)/num
        tl=max(tmin*Re,(1-p1)/stz)
        tr=tup/Re**2
        if tr<tl:continue
        t=tr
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
                g.feed.append(info+(l,h))
        return max(pp) if pp else 0
    return feasible


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    import review_r8_wide as wide
    wide.no_pruning=geometry_slices
    g.table()
    wide.sector(*argv[1:])
