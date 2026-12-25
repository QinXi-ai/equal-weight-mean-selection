"""Use the true reciprocal denominator to exclude negative exceptional labels."""
from collections import Counter
from sys import argv
from anchor_rational import F,hi,lo,sqrt,root
import review_band4_fine as fine
import review_band4_cauchy as costs
import review_band5_signed as signed
import review_axis_latent as latent
import review_band5_penalty as losses

g=signed.g
stats=Counter()
previous=costs.shift
rotation=latent.bottom
oldpenalty=losses.penalty


def negative(U,Up,H,Hp,G,eta,kp,a,A,K,c,L,R,J,Jp,m,l,h,rhs,neg):
    # At the actual a, x_i=(H/U)*(eta-g_i) so that
    # (t_i/U)/x_i=1/[H*(kappa+2*(eta-g_i))] for every positive t_i.
    assert min(U,H,kp,a,K,c)>0 and U<=Up and H<=Hp and a<=A
    d0=max(F(0),a-h/(U if h>=0 else Up))
    d1=min(K,A-l/(Up if l>=0 else U))
    if d0>d1 or d1<=0:return None
    X=eta-G-(c+l)/(Hp if c+l>=0 else H)
    x=min(K,Hp*X/U)
    t=min(d1,max(d0,K/2))
    cross=max((K-2*d)*s for d in (d0,d1) for s in (L,R))
    den=m*t*(K-t)+cross/(U if cross>=0 else Up)-J/Up**2
    num=max(0,(K-(d1 if L>=0 else d0))*L-Jp/U)
    if den<0 or not den and num:return None
    slack=rhs*K-J-(num*num/den if num else 0)
    if slack<0:return None
    if X<=0:return F(0),slack/K
    if x>=K:return neg,slack/K
    fee=(K-x)*c*c
    if fee>slack*Hp*(kp+2*X):return F(0),slack/K
    return min(neg,hi(slack*x/fee)),slack/K


def shift(T,Tp,U,Up,m0,m,c,C,yB,YB,B0,z,neg,A,K,Q,l,h):
    pair=previous(T,Tp,U,Up,m0,m,c,C,yB,YB,B0,z,neg,A,K,Q,l,h)
    if pair is None:return None
    neg,z=pair
    state=g.signed_post.__self__
    data=state.args
    state.coord[l,h]=C
    H,Hp,G=data[4:7]
    a=max(g.emin,g.nexar,min(row[-2] for row in g.feed))
    den=T*U*a-Q
    if den<=0:return pair
    w,W=T/Up,Tp/U
    L=(w if l>=0 else W)*l
    R=(W if h>=0 else w)*h
    J=max(m0*c*c,yB+w*max(F(0),l,-h)**2)
    Jp=YB+W*max(l*l,h*h)
    kp=2*g.down_top-1-g.b*g.stx/g.chiN[1]**2
    rhs=Q+max(((T if l>=0 else Tp)*l-Q)**2,((Tp if h>=0 else T)*h-Q)**2)/den
    val=negative(U,Up,H,Hp,G,g.etap,kp,a,A,(1+A)*g.Scap,c,L,R,J,Jp,m,l,h,rhs,neg)
    stats['checks']+=1
    if val is None or (not val[0] and R<m0*c):
        stats['excluded']+=1
        return None
    val,avail=val
    J0=Hp*kp+2*(Up*A-l)
    if J0<=0:return None
    coord=max(F(1,10**10),hi(avail+sqrt(avail*(avail+J0))))
    if coord<C:
        stats['coordinate']+=1
        state.coord[l,h]=coord
    stats['improved']+=int(val<neg)
    stats['none']+=int(not val)
    return val,z


def cap_rotation(low,high,eta,b,*args):
    assert 0<high<eta and low<high
    return rotation(low,high,high,1-high,*args)


def basic(alt,orig,w,D,P,h,pmax):
    return latent.mix(*alt,w,D,P) or latent.mix(*orig,w,D,P)


def cap(t,P,energy,kap,eta,H,Hp,G,l):
    assert 0<t<F(1,2) and P>0 and energy>=0 and 0<H<=Hp and kap>0
    def over(x):
        gap=G-eta+kap*x/(1-2*x)
        z=(H if gap>=0 else Hp)*gap+l
        return x*max(F(0),z)**2>energy*max(0,1-x/P)
    if not over(t):return t
    low,high=F(0),t
    for _ in range(11):
        mid=(low+high)/2
        if over(mid):high=mid
        else:low=mid
    return min(t,hi(high))


class Post(fine.Post):
    def __init__(self,*args):
        super().__init__(*args)
        g.vertex_limit=self.vertex_limit

    def reduce(self,n0,n1,z):
        self.coord_top=None
        result=super().reduce(n0,n1,z)
        if result is not None and self.rows:
            self.coord_top=max(self.coord[l,h] for l,h,neg,_,a in self.rows
                               if neg>=n0 and a<=min(n1,neg))
        return result

    def vertex_limit(self,val):
        return val if self.coord_top is None else min(val,self.coord_top/self.fmin)

    def after(self,B0,B1,y0,y1,m0,m,res):
        self.coord={}
        self.coord_top=None
        result=super().after(B0,B1,y0,y1,m0,m,res)
        if result is None or self.span is None:return result
        z,t,sh,neg,omega,op=result
        if not 0<t<F(1,2):return result
        T,Tp,U,Up,H,Hp,G,Gp=self.args[:8]
        u=cap(t,Tp-U*m0,Up*z*B1,g.kap,g.etap,H,Hp,G,self.span[0])
        stats['residual cap']+=int(u<t)
        return z,u,sh,neg,omega,op

    def direct(self,*args,**kwargs):
        m,neg,omega,op=args[:4]
        if neg or self.span is None or not m:return super().direct(*args,**kwargs)
        T,Tp,U,Up,H,Hp,G,Gp,m0,M,yb=self.args
        l,h=self.span
        gap=self.cut-h
        top=hi(max(abs(g.Gfloor)+F(1,10**8),min(op,Gp-gap/(Hp if gap>=0 else H))))
        if top>=g.etap:return super().direct(*args,**kwargs)
        stats['cap']+=1
        assert latent.bottom is rotation
        old=g.g,self.bounds
        try:
            g.g=top
            latent.bottom=cap_rotation
            self.bounds=signed.moments(*self.args,l,h,g.Gfloor,top)
            opts=dict(kwargs,selector=basic)
            z=super().direct(*args,**opts)
        finally:
            g.g,self.bounds=old
            latent.bottom=rotation
        if z is not None:
            stats['law']+=1
            return z
        return super().direct(*args,**kwargs)


def penalty(B0,B1,y0,y1,m,db,sh):
    result=oldpenalty(B0,B1,y0,y1,m,db,sh)
    g.signed_post.__self__.fmin=root(max(g.f0**2,(B0*(1-y1)-g.defect-result/4)/(1+result)))
    return result


def run(*args):
    saved=fine.Post
    try:
        assert costs.shift is previous and not hasattr(g,'vertex_limit')
        costs.shift,fine.Post=shift,Post
        losses.penalty=penalty
        print('pointwise negative exclusion',flush=True)
        return fine.run(*args)
    finally:
        costs.shift,fine.Post=previous,saved
        losses.penalty=oldpenalty
        if hasattr(g,'vertex_limit'):del g.vertex_limit
        print('pointwise negative checks',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
