"""Unit-slope affine law, with second moments from the two-dimensional regression.
Run in its own process. The local box function uses the same module variables
as guard_axis_shift. Only the middle and count subdivision differ.
"""
from sys import argv
from types import FunctionType
from anchor_rational import F,sqrt,hi as up,lo as down
import review_band6_joint as joint
import review_axis_latent as latent
import review_band6_diag as diag

g=joint.g


def moments(M,m0,neg,omega,op,yb,G,GL,rr,v,V,P):
    c,e=latent.costs(M,neg,omega,op,yb)
    u=min(F(1),g.Utop/g.b)
    ul=g.U/g.down_top
    assert 0<ul<=u
    beta=g.beta
    a=1-beta*u*M
    d=1-u*e
    det=a*d-beta*u*u*c*c
    dev=(sqrt(V)+sqrt(M))/P
    cross=rr*v/g.H
    if min(a,d,det)>0:
        v=min(v,sqrt(a/det-1))
        Gabs=max(G,-GL)
        dev=min(dev,sqrt(beta*(d/det-1)+2*beta*Gabs*u*c/det+Gabs**2*v**2))
        cross=rr*v/g.H
        if ul>=F(1,2):
            base=min(sqrt(M*yb)/g.newT,g.newG*c)
            if m0>0:base=min(base,c*c/(4*m0))
            num=-(1-u)*m0*g.Gmin**2+(2*u-1)*base+u*yb/g.H**2
            if hasattr(g,'signed_cross'):
                num=min(num,g.signed_cross(ul,u,num))
            cross=min(cross,max(0,num)/det)
    return v,up(dev),up(cross)


def score_fields(sc,signed):
    """The symmetric fallback bounds both directions by its single maximum."""
    if len(sc)==7:
        act,Q,W,v,eps,epsA,score=sc
        return act,Q,W,v,eps,epsA,eps,W,W,score
    assert len(sc)==10 and signed
    return sc


def box(B0,B1,y0,y1,x0,x1,debug=False,fields=score_fields):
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
    if 'integer_start' in globals():
        if not integer_start(B0,B1,y0):return {}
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
    if 'signed_post' in globals():
        res=signed_post(B0,B1,y0,y1,m0,M,res)
        if res is None:return {}
    z,t,sh,neg,omega,op=res
    def run(neg,z):
        V=min(Vmax,B1+quarter)
        P=newT-Utop*M
        sh=sqrt(M*y1*B1/(newT*P))
        db=up(2*sh+M*V/(newT*P))
        dmin=down(2*root(m0*y0*B0/(newT*(newT-U*m0)))+m0*(B0+quarter-defect)/(newT*(newT-U*m0)))
        if 'law_penalty' in globals():
            db=law_penalty(B0,B1,y0,y1,M,db,sh)
            dmin=db
        ratio=B1/(f0*f0)
        if B0*(1-y1)>defect+db/4:
            ratio=min(ratio,(1+db)/(1-y1-(defect+db/4)/B0))
        ratio=up(ratio)
        f=sqrt(max(f0*f0,(B1*(1-y0)-dmin/4)/(1+dmin)))
        if 'law_penalty' in globals():
            f=sqrt(max(f0*f0,(B1*(1-y0)-defect-dmin/4)/(1+dmin)))
        rr=sqrt(min(V,(y1*B1+V*db)/(1+db)))
        G=up(min(g,newG+Utop*sh/newH))
        GL=max(Gfloor,Gmin-Utop*sh/H)
        if 'signed_gain' in globals():
            G,GL=signed_gain(G,GL)
            if GL>G:return {}
        sc=scores(M,neg,omega,op,y1*B1,G,GL,f)
        if sc is None:return 'act'
        act,Q,W,v,eps,epsA,eplus,Wcore,Wminus,score=fields(sc,'singleton_anchor' in globals())
        if not debug and act>1:return 'act'
        D=1-beta-2*G
        p=1-G
        if eps>=p:return 'eps'
        high=1-GL+eplus
        v,dev,cross=slope_moments(M,m0,neg,omega,op,y1*B1,G,GL,rr,v,V,P)
        Bstar=up(max(1+cross,rr*v/H-1)+V/(D*H*P**2))
        simple=1+down_top/(D*P)
        tilt=F(1)
        pos=F(1,4)
        slope=F(1) if B0*(1-y1)>defect+db/4+f0*f0*(1+db) else F(0)
        qmin=down(1-tilt*eps/p)
        big=up((1+Wcore+high/(D*P))/(H*qmin))
        small=f0*big
        lower=1-(tilt-pos)*dev/(2*p)
        assert D>0 and qmin>0 and lower>0
        b2=up(f*f/(H*H)*min((simple**2+(v+dev/(D*P))**2)/qmin,
                  simple**2*(2-lower)+(v+(1/(D*P)+simple*tilt/p)*dev)**2/qmin))
        core=up((Bstar+sqrt(Bstar**2+4*b2*lower))/(2*lower))
        Lam=up(max(f*big,core))
        lam_min=1-(etap-min(0,GL))/(D*P)
        if slope:
            prod=tilt*v*dev/(p*qmin)
            slope_ok=(lam_min*(1-prod)>=slope*Lam*sqrt(Utop*newT*ChiHi)/(p*P*qmin))
            slope_ok=slope_ok and slope*V*big/(p*P)<=lam_min*(1-rr*v/H)
            if not slope_ok:slope=F(0)
        skew=min(1,f*(big+slope/(p*P*qmin)))
        sd=up(1+f*(1+skew)+sqrt(quarter+f*f*skew**2+rr*rr))
        sd=min(sd,up(1+2*f+sqrt(V)))
        if slope and 'radius_bound' in globals():
            sd=min(sd,radius_bound(f,skew,V))
        anchor=epsA+sd/C
        if 'edge_ratio' in globals():
            anchor=epsA+sd/max(C,ChiLo*Rb**2/stz)
        la=down(p-eps-sd/P)
        high=up(high+sd/P)
        if 'singleton_anchor' in globals():
            anchor=singleton_anchor(epsA,sd,H,max(C,ChiLo*Rb**2/stz),ChiHi*Re**2/stx)
            if not debug and anchor>=1:return 'anchor'
        elif not debug and (anchor>1 or F(3,2)*tau*(1+sig+anchor)>1):return 'anchor'
        check_small=la*P<=2
        if check_small and (la<=0 or 'tiny_layers' not in globals()):return 'k'
        assert sd<p*P
        if not debug and not slope and small>globals().get('small_limit',F('.64')):return 'small'

        varying=slope and 'state_amplitude' in globals()
        if varying:
            margin=lam_min*(1-prod)-Lam*sqrt(Utop*newT*ChiHi)/(p*P*qmin)
            Vlow=(B0*(1-y1)+quarter-defect)/(1+db)
            Ptop=(1-GL)*(tup-U*m0)
            Htop=sqrt(Utop*min(tup*ChiHi,Re**2/(4*stx)))
            assert margin>=0 and Vlow>=quarter+f0*f0 and min(Ptop,Htop)>0
            rhs=Bstar-down(Vlow*margin/(Ptop*Htop))
            core=max(F(1),up((rhs+sqrt(rhs**2+4*b2*lower))/(2*lower)))
        def K(l):
            u=l-p
            a=1+min((slope*u),tilt*u+(tilt-slope)*sd/P,pos*u+(slope-pos)*sd/P)/p
            if not slope:a=1+min(tilt*(u+sd/P),pos*(u+sd/P))/p
            assert a>0 and l>0
            if varying:
                a=state_amplitude(l,a,sd/P,p,qmin,f*big*qmin,core,Lam)
            return up(a/l),up(a*a/l)
        def slice0(la,high,K1,K2):
            o=up(t/P)
            if 3*o>=1:return 'wt'
            uv=cut*(1-fall*y0)*sqrt(max(1,ratio))
            if 'vertex_limit' in globals():uv=vertex_limit(uv)
            a=up((Lam*K1+3*o*f/(D*H))*uv/(1-3*o))
            if 2*o*a>=1:return 'center'
            R=up((1+o)*a/(1-2*o*a))
            E=up(((Lam*sqrt(K2)+3*o*f*sqrt(high)/(D*H))/
                   ((1-2*o)*(1-2*o*a)))**2*Utop*z*ratio)
            E=up(E*(1-1/(high*tup)))
            X=up(t*high)
            if 'weight_bounds' in globals():
                R,E,cold=weight_bounds(Lam*K1,Lam*sqrt(K2),f/(D*H),f,high,P,o,z,ratio,y0,R,E,m0)
            if R>=half or X>=half:return 'spread'
            de=1-X-(1-2*X)*R
            dp=1-X+(1-2*X)*R
            rho=X*(1+2*R)/(1+R)
            if de<=E or rho>=1:return 'energy'
            k=F(-((-la*P)//1))
            if check_small:k=max(F(3),k)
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
            if rat>1 and 'edge_ratio' in globals():
                rat=min(rat,edge_ratio(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0))
            if rat>1 and 'weight_bounds' in globals() and cold:
                fmin=root(max(f0*f0,(B0*(1-y1)-defect-db/4)/(1+db)))
                rat=min(rat,weight_ratio(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,fmin))
                if rat>1 and 'sign_ratio' in globals():
                    rat=min(rat,sign_ratio(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,fmin,
                                           Lam*K1,Lam*sqrt(K2),f/(D*H),f,o,ratio,
                                           varying,sd/P,p,qmin,core,Lam,Wminus))
            if not debug and rat>1:return 'precision'
            return dict(M=M,act=act,eps=eps,anchor=anchor,small=small,W=W,Lam=Lam,
                        R=R,X=X,energy=E/de,kdy=dy,dz=dz,ratio=rat,ik=1/k,iS=1/S)


        knots=[p-sd/P,p+sd/P]
        if varying:knots.append(sd/P+p*qmin)
        if check_small:
            uv=cut*(1-fall*y0)*sqrt(max(1,ratio))
            if 'vertex_limit' in globals():uv=vertex_limit(uv)
            if not tiny_layers(K,knots,la,high,P,tup-U*m0,t,D,Lam,f,H,uv):return 'k'
            la=max(la,3/(tup-U*m0))
            if la>=high:return 'k'
        per=[la]+sorted(set(x for x in knots if la<x<high))+[high]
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
        if 'signed_post' in globals():
            row=signed_range(n0,n1,z1)
            if row is None:continue
            n1,z1=row
        u=run(n1,z1)
        if not isinstance(u,dict):return u
        for k,w in u.items():maxima[k]=max(maxima.get(k,0),w)
    return maxima


def run(*args):
    assert __debug__ and not hasattr(g,'slope_moments')
    original=g.box
    save=joint.bins.direct
    quick=tuple(map(F,('1','.75','.6','.5','.45','.4','.35','.3')))
    def fast(*args,**kwargs):
        kwargs.setdefault('tilts',quick)
        return save(*args,**kwargs)
    try:
        g.slope_moments=moments
        g.box=FunctionType(box.__code__,vars(g),box.__name__,box.__defaults__)
        joint.bins.direct=fast
        print('unit slope with joint moments',quick,flush=True)
        return joint.run(*args)
    finally:
        g.box=original
        joint.bins.direct=save
        del g.slope_moments


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':diag.main(run,argv[2:])
    elif not run(*argv[1:]):raise SystemExit(1)
