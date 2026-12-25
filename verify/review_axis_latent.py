"""Additional sufficient checks at an existing axis box.

Imported from a separate process only. This does not edit the main guard.
"""
import guard_axis_shift as g
from anchor_rational import F,root,sqrt,hi as up
from review_no_dummy import passes


def mix(a,z,b,v,wt,D,P,steps=8):
    """Check allocation including the two actual column sums."""
    def good(k,r,p):
        return passes(k,r,wt,D,P,p,root=sqrt)
    if a+b>1:return False
    if not z+v:return True
    # Try two allocation formulas before binary search.
    for x in (max(a,min(1-b,z/(z+v))),a+(1-a-b)*z/(z+v)):
        if good(a,z,x) and good(b,v,1-x):
            return True
    lo,hi=a,1-b
    for _ in range(steps):
        mid=(lo+hi)/2
        if good(a,z,mid):
            if good(b,v,1-mid):
                return True
            hi=mid
        else:
            lo=mid
    return False


def position_bound(lo,T,kap,at):
    """Use eta-g_i = kap*t_i/(1-2*t_i) before maximizing in t_i."""
    a=kap*at
    assert 0<T<F(1,2) and a>=0
    if (1-2*T)**2>=2*a*T*(1-T):
        y=T-a*T*T/(1-2*T)
    else:
        s=root(a/(a+2))
        y=(1-s)/(2*(1+s))
    return up((1-lo)*y)


def bottom(low,high,eta,b,beta,U,m,h,left,right,c,e):
    """Bounds on column maxima squared and products with tilted sums."""
    d=high-low
    at=(1-h)/d
    sa=h-low*at
    assert 1-b==eta and low<=eta<=high and sa>=0
    if low>=0:
        ak=eta**2/b**2
        bk=beta/b**2
        ma=eta*U/b*(sa*c+at*e)
        mb=beta*U/b*(h*m+(1-h)*right)
    else:
        den=beta+low**2
        edge=beta+low*eta
        assert edge>=0
        ak=beta*(eta-low)**2/(b**2*den)
        bk=max(den/(1-low)**2,edge**2/(b**2*den))
        ma=beta*(eta-low)*U/(b*den)*min(d*right,(sa-low*at)*c+at*e-low*sa*m)
        u=left/m
        if h<1:
            u=max(u,min(right/m,-((1-h)*den+h*low*d)/(2*(1-h)*low*d)))
        mb=max(1/(1-low),edge/(b*den))*U*m*(h+(1-h)*u)*(den+low*d*u)
    return ak,ma,bk,mb


def costs(m,neg,omega,op,yb):
    c=up(omega*m+(g.g-omega)*neg)
    e=up(omega**2*m+(g.g**2-omega**2)*neg)
    e=min(e,up(op**2*m+(g.g**2-op**2)*neg+g.sig**2*yb/g.U**2))
    c=min(c,sqrt(e*m),max(up(op*m+(g.g-op)*neg),up(g.sig*sqrt(m*yb)/g.U)))
    return c,e


def regression(m,c,e,G,GL,lower):
    a=1-g.beta*m
    d=1-e
    det=a*d-g.beta*c*c
    if min(a,d,det)<=0 or g.beta*m+e>=1:
        return None
    cn=min(c,max(0,-lower)*m)
    beta=g.beta
    sig=g.sig
    gn=max(0,-GL)
    assert gn<=G
    denom=g.b*det
    def rect(r,R,s,S):
        return tuple((x,y) for x in (r,R) for y in (s,S))
    ranges=(
        rect(0,d,-cn,c),
        rect(-beta*cn,beta*c,0,a),
        rect(-beta*max(gn*c,G*cn),beta*(d+G*c),-beta*cn-gn*a,beta*c+G*a),
        rect(-sig*beta*c,beta*(d+sig*cn),-beta*cn-sig*a,beta*c))
    def apply(bound):
        Q,W,E,EA=tuple(up(max(bound(r,s) for r,s in x)/denom) for x in ranges)
        return Q,W,min(E,up(beta*Q+G*W)),min(EA,up(beta*Q+sig*W))
    return apply


def evaluate(Q,W,E,EA,v,G,f):
    score=max(E*2,EA*F('1.35'))+f*(1+W)/(1-F('.92')*E/(1-G)) if F('.92')*E<1-G else F(100000)
    score=max(score,EA*3)
    return F(0),Q,W,v,E,EA,score


def linear(low,high,h,D,upmass,lomass):
    def bound(r,s):
        x=r+s*low
        y=r+s*high
        p=abs(y)*D+abs(y*h-x)*lomass
        q=abs(x)*D/h+abs(y-x/h)*upmass
        # If the coefficients have the same sign, their lower tail
        # is also bounded by the whole expected positive mass.
        if min(x,y)>=0:
            return max(q if x>=h*y else p,min(p if x>=h*y else q,x*lomass+y*upmass))
        if max(x,y)<=0:
            return bound(-r,-s)
        return max(p,q)
    return bound


def direct(m,neg,omega,op,yb,G,GL,f,verbose=False,nlow=0,gneg=None,
           zlow=None,zhigh=None,tilts=None,mean_cap=None,selector=None):
    hi,lo,beta=g.g,g.Gfloor,g.beta
    if m<=0 or hi<=lo or hi*lo+g.b*g.stx/g.chiN[1]**2<0:
        return None
    c,e=costs(m,neg,omega,op,yb)
    # Negative outliers have g_i >= Gmin. Nonnegative outliers satisfy
    # g_i <= op. All mass and shape bounds here are unconditional.
    opc=max(op,lo)
    mtop=max(0,min((hi-lo)*m,(max(g.newG,lo)-lo)*m+sqrt(m*yb)/g.H,
                   (opc-lo)*m+(hi-opc)*neg))
    if mean_cap is not None:
        mtop=min(mtop,m*max(0,mean_cap-lo))
    if gneg is None:gneg=g.Gmin
    d=hi-lo
    Z0=max(0,gneg-lo)*nlow/d
    if zlow is not None:
        Z0=max(Z0,zlow)
    if zhigh is not None:
        mtop=min(mtop,zhigh*d)
    Z1=mtop/d
    if Z0>Z1:return None
    mbot=max(0,min(d*(m-Z0),(hi-g.Gmin)*m+sqrt(m*yb)/g.H))
    assert hi>=abs(lo)
    c=min(c,max(abs(lo*m+d*Z0),max(lo,0)*m+(hi-max(lo,0))*Z1))
    e=min(e,lo*lo*m+(hi*hi-lo*lo)*Z1)
    apply=regression(m,c,e,G,GL,lo)
    if apply is None:return None
    # A normalized regression matrix may pass even if this separate,
    # unscaled variance estimate is not defined. Let the caller subdivide.
    if beta*m+e>=1:return None
    v=sqrt(e/(1-beta*m-e))
    # Use the mean slope of the mass distribution padded at lo.
    assert 1-2*hi+lo>0
    w=up(g.Utop*((1-lo)*m-d*Z0))
    upmass=up((1-lo-mtop/m)*g.Utop*mtop/(hi-lo))
    lomass=up((1-lo)*g.Utop*mbot/(hi-lo))
    pmax=up((1-lo)*g.Tmax)
    ak=(beta+hi*hi)/g.b**2
    bk=beta*(hi-lo)**2/((1-lo)**2*(beta+hi*hi))
    best=None
    if tilts is None:tilts=(F(j,20) for j in range(20,2,-1))
    schedule=None
    if hasattr(apply,'schedule'):
        schedule=apply.schedule(lo,hi,upmass,lomass,tilts,v,G,f)
        tilts=schedule
    for h in tilts:
        assert 0<h<=1
        if h*hi<lo:continue
        left,right=Z0/m,Z1/m
        mid=left
        if h<1:
            mid=max(left,min(right,((1-lo)*(1-h)-d*h)/(2*d*(1-h))))
        tilt_mass=g.Utop*m*(1-lo-d*mid)*(h+(1-h)*mid)
        wt=up(min(w,h*w+(1-h)*upmass,tilt_mass))
        at=(1-h)/(hi-lo)
        sa=h-lo*at
        D=min(pmax,position_bound(lo,g.Tmax,g.kap,at))
        cm=min(c,max(lo,0)*m+(hi-max(lo,0))*Z1)
        ma=g.Utop/g.b*(beta*m*sa+(beta*at+hi*sa)*cm+at*hi*e)
        mb=g.Utop*beta*(hi-lo)**2*m/((1-lo)*(beta+hi*hi))
        center=Z0/m
        if 2*h<1:center=max(center,min(Z1/m,(1-2*h)/(2*(1-h))))
        mb*=(h+(1-h)*center)*(1-center)
        ma=min(ak*wt,ma)
        mb=min(bk*wt,mb)
        P=h*(1-pmax)
        alt=bottom(lo,hi,g.etap,g.b,beta,g.Utop,m,h,Z0,Z1,cm,e)
        if selector is None:
            if not mix(*alt,wt,D,P) and not mix(ak,ma,bk,mb,wt,D,P):
                continue
        elif not selector(alt,(ak,ma,bk,mb),wt,D,P,h,pmax):
            continue
        if schedule is not None:return schedule[h]
        d0=max(F(20,7),sqrt(wt)+1) if h<1 else max(2,sqrt(wt)+1)
        bound=linear(lo,hi,h,d0,upmass,lomass)
        entry=evaluate(*apply(bound),v,G,f)
        if verbose:
            print('direct',float(h),tuple(round(float(x),5) for x in entry))
        if best is None or entry[-1]<best[-1]:
            best=entry
    return best


def divided(m,neg,omega,op,yb,G,GL,f,verbose=False,n=6,gneg=None):
    rows=[]
    for i in range(n):
        lo,hi=i*neg/n,(i+1)*neg/n
        raw=direct(m,hi,omega,op,yb,G,GL,f,nlow=lo,gneg=gneg)
        if verbose:print('range',float(lo),float(hi),raw and tuple(round(float(v),5) for v in raw))
        if not raw:return None
        rows.append(raw)
    return tuple(max(z) for z in zip(*rows))


def shapes(m,neg,omega,op,yb,G,GL,f,verbose=False,n=6,mean_cap=None,tilts=None):
    lo,hi=g.Gfloor,g.g
    if m<=0 or hi<=lo:return None
    opc=max(op,lo)
    top=min(m,((max(g.newG,lo)-lo)*m+sqrt(m*yb)/g.H)/(hi-lo),
            ((opc-lo)*m+(hi-opc)*neg)/(hi-lo))
    if mean_cap is not None:
        top=min(top,m*max(0,mean_cap-lo)/(hi-lo))
    rows=[]
    for i in range(n):
        left,right=top*i/n,top*(i+1)/n
        raw=direct(m,neg,omega,op,yb,G,GL,f,zlow=left,zhigh=right,
                   mean_cap=mean_cap,tilts=tilts)
        if verbose:print('shape',float(left),float(right),raw and tuple(round(float(v),5) for v in raw))
        if not raw:return None
        rows.append(raw)
    return tuple(max(z) for z in zip(*rows))


def probe():
    R,end,left,right,width=map(F,(8,'8.25','.750','.763','.01'))
    p=g.water.verify(R,end,left,right,width,scale=8)
    original=g.scores
    def test(*args):
        old=original(*args)
        print('baseline',old and tuple(round(float(x),6) for x in old))
        new=shapes(*args,verbose=True)
        print('new',new and tuple(round(float(x),6) for x in new))
        return new or old
    g.scores=test
    g.parameters(R,end,p,F('.185'),F('.29'))
    flags=('1.241545','1.241558','.291693','.291695','.933594','.933601')
    try:
        ans=g.box(*map(F,flags),debug=False)
    finally:
        g.scores=original
    assert isinstance(ans,dict) and ans['ratio']<=1
    print('result',ans if isinstance(ans,str) else {k:float(v) for k,v in ans.items()})
    print('PASS reviewed box',flags,'ratio <=',up(ans['ratio']))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    probe()
