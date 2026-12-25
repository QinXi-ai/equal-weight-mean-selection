"""Two-moment sampling of a specified group of large tail labels.

The uniform candidate subset can be replaced by a balanced subset with
identical inclusion probabilities up to order two. This is used here
only for the (much larger) principal component of the mixture.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import sqrt,ceil
import sys
from finite_bridge_twin import (I,UNIT,high,low,values,sparse_moments,sparse,
    positive_law,plus,times,mul,proves,trial)
from finite_bridge_atomic_rows import TOOLS,shapes
from universal_geom_min_guard import Guard as Minimum
from finite_bridge_joint import Guard as Joint


@lru_cache(maxsize=256)
def parameters(d,n,h,H,m):
    vv=values(d,n,n,h)
    if not vv:return None
    X,g,p,_=vv
    ss=sparse_moments(X,H)
    if not ss:return None
    gs,u,A,B,C=ss
    if H==h-1:
        G=gs+(gs-1)*u
        L=1-u*u/G
        der=-2*u/G+(gs-1)*u*u/G**2
        A,B=A*L+B*(1+u-L),(1+u)*(B+(A-B)*der)
        if not A<h:return None
        C=I(0)
    pp=positive_law(d,h,m,p,A,B,C,center=True)
    if not pp:return None
    t,a,v,c=pp
    j=h-1
    y=a/m
    dy=v/m
    w=((y-F(j,m-1))**2+F(j*(m-h),m*(m-1)**2)).sqrt()
    dw=(y-F(j,m-1))*dy/w
    return X,g,ss,y,dy,w,dw


def gram(g,y,dy,w,dw):
    G=[g,g-1]
    U=[I(1),I(1)]
    A=[g*y,g*dy-y]
    C=[g*w,g*dw-w]
    N=mul(U,C,C)
    H=plus(mul(A,plus(G,times(-1,mul(U,A)))),N)
    return G,U,A,C,N,H


def check_spectrum(g,y,dy,w,dw,z,s,R,RH,C0):
    G,U,A,C,N,H=gram(g,y,dy,w,dw)
    l=I(-1)
    r=high(2*z/(1-g)-1)
    b=low(2*s/(1-g)-1)
    if not (0<s<z<F(1,2) and 0<=RH<R and C0>=F(1,2)):return False
    if not (proves(plus(H,[I(-F(1,1<<45))]),l,r)
            and proves(plus(A,C),l,r) and proves(plus(A,times(-1,C)),l,r)
            and proves(plus(G,times(-1,mul(U,plus(A,C)))),l,r)
            and proves(plus(G,times(-1,mul(U,plus(A,times(-1,C))))),l,r)):return False
    if not (proves(plus(times(R,H),times(-1,N)),l,r,18)
            and proves(plus(times(RH,H),times(-1,N)),b,r,18)):return False
    lo=plus(times(C0,H),N)
    hi=plus(times(1-C0,H),times(-1,N))
    return proves(plus(times(4,mul(lo,hi)),times(-1,mul(C,C,G,G))),l,r,20)


def required(d,m,k):
    assert 1<m<d and 1<=k<=d
    return (m*k-max(m,k))//(d-1)


@lru_cache(maxsize=256)
def inner(d,n,h,H,m,z0,tool):
    class InnerOnly:
        # The full geometry check is delayed until all profiles are known.
        def __init__(self,dd,nn,X):
            assert (dd,nn)==(d,n)
        def certify(self,z):
            assert z==z0
            return 'exchange'
    if tool.endswith('+closed'):
        from finite_bridge_closed import strategy
        fine=strategy(TOOLS[tool[:-7]])
    else:fine=TOOLS[tool]
    return trial(d,n,h,H,m,z0,end=n,fine=fine,guard=InnerOnly) is not None


def proof(rec):
    d,n,h,H,m,z0,tool,z,s,k,R,RH,C0=rec
    assert 3<=H and H in (h-1,h) and h<m<=min(n,d-1)
    assert z0<z<F(1,2) and 1<=k<=d
    if not inner(d,n,h,H,m,z0,tool):return None
    obj=parameters(d,n,h,H,m)
    if obj is None:return None
    X,g,ss,y,dy,w,dw=obj
    if not sparse(H,*ss,z,refresh=True):return None
    if not check_spectrum(g,y,dy,w,dw,z,s,R,RH,C0):return None
    L=required(d,m,k)
    if L<1 or (L-1)*RH+(m-L)*R>C0:return None
    return X,n-(k-1)*z-(d-k+1)*s


def guard_class(base):
    class Stratified(base):
        def exchange(self,a,c,z):
            return super().exchange(a,c,z if c<=self.bound else self.z0)
    return Stratified


def check(rec,base=Minimum,replay=None,depth=14):
    core=proof(rec)
    if core is None:return None
    d,n,_,_,_,z0,_,z,*rest=rec
    X,A=core
    g=guard_class(base)(d,n,X,**({} if base is Minimum else {'replay':replay}))
    g.z0=z0
    g.bound=A
    trace=[]
    mode=g.certify(z,depth=depth,trace=trace)
    return mode,trace,getattr(g,'atoms',[]),g.stats


def float_hint(d,n,h,H,m,z0,tool):
    import numpy as np
    obj=parameters(d,n,h,H,m)
    if not obj:return
    X,g,ss,y,dy,w,dw=obj
    gs=float(ss[0])
    g,y,dy,w,dw=map(float,(g,y,dy,w,dw))
    limit=min(.46,(1-gs*gs)/2+0.014)
    xstar=(1-g)/2
    xs=np.unique(np.r_[np.linspace(0,limit,4001),xstar])
    u=xs/xstar-1
    G=1-2*xs
    U=1+u
    A=g*y+u*(g*dy-y)
    C=g*w+u*(g*dw-w)
    HH=A*(G-U*A)+U*C*C
    R=U*C*C/np.maximum(HH,1e-15)
    r=C*G/np.maximum(HH,1e-15)
    ok=((U*(A+np.abs(C))<G)&(A>=np.abs(C))&(np.abs(r)<1))
    margin=(1+np.sqrt(np.maximum(0,1-r*r)))/2-R
    hints=[]
    for v in np.linspace(float(z0),limit,88)[1:]:
        z=F(int(v*65536),65536)
        if z<=z0:continue
        idx=np.searchsorted(xs,float(z),'left')+1
        if not np.all(ok[:idx]):break
        RR=F(ceil((R[:idx].max()+1e-9)*10**10),10**10)
        C0=F(int((margin[:idx].min()-1e-8)*10**10),10**10)
        if C0<F(1,2):break
        suffix=np.minimum.accumulate((-R[:idx])[::-1])[::-1]
        high_R=-suffix
        sl=np.searchsorted(xs,xstar)+1
        denom=float(RR)-high_R[sl:]-1e-7
        needed=1+np.maximum(0,np.ceil(float((m-1)*RR-C0)/np.maximum(1e-10,denom)))
        valid=(denom>1e-8)&(needed<=m-1)
        if not valid.any():continue
        # Inverting the floor bound is easy, but the final verification
        # always substitutes the selected integer k.
        k=np.where(needed<=m*(m-1)/(d-1),np.ceil(needed*(d-1)/m)+1,
                   np.ceil(needed*(d-1)/(m-1)))
        cost=(k-1)*float(z)+(d-k+1)*xs[sl:idx]
        cost[~valid]=np.inf
        a=int(np.argmin(cost))
        if not cost[a]<n-1:continue
        s=F(ceil(xs[sl+a]*10**8),10**8)
        RH=F(ceil((high_R[sl+a]+1e-8)*10**10),10**10)
        if not s<z:continue
        rec=(d,n,h,H,m,z0,tool,z,s,int(k[a]),RR,RH,C0)
        hints.append((n-float(cost[a]),rec))
    yield from hints


def front(rec):
    hints=list(float_hint(*rec))
    prev=-1
    for cap,t in reversed(hints):
        if cap>prev:
            out=proof(t)
            if out is not None:
                prev=cap
                yield out[1],t


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    for row in sys.argv[1:]:
        d,n=map(int,row.split(','))
        file=1 if d<=100 else 2 if d<=512 else 3
        rec=next((r for r in shapes(f'finite_bridge_atomic_shapes_{file}.csv') if r[:2]==(d,n)),None)
        if rec:
            candidates=list(front(rec))
            print(d,n,'old',round(float(rec[5]),5),'count',len(candidates),
                  [(round(float(r[7]),5),round(float(a),3)) for a,r in candidates[::max(1,len(candidates)//8)]],
                  flush=True)
