"""Search mixtures of two rank-one laws with different numbers of positions."""
from fractions import Fraction as F
import sys
from finite_bridge_twin import (I,choose,values,determinant,bracket,curve)
import finite_bridge_tight as tight
import finite_bridge_gradient as gradient
import finite_bridge_offset as offset


def coefficient(m,h,a,v):
    j=h-1
    D=F(m-1,m)*(a-F(m*j,m-1))**2+F(j*(m-h),m-1)
    return F(j*(m-h),m)*v**2/D


def residual(d,h,p,m,n,A,V,lo,hi,sign):
    j=h-1
    D=F(j*h,d-2*h+1)
    v=p+D
    c=j*(h+2*D)
    C=coefficient(m,h,A,V)
    def triple(t):return p+t*(p-A),v+t*(v-V),c+t*(c-C)
    def test(t):return sign*determinant(n,h,*triple(t))
    t=bracket(test,lo,hi)
    if t is None or not t>0:return None
    a,b,cc=triple(t)
    if not (a>j and a<h and cc>0):return None
    return (A,V,C),(a,b,cc),t


def precise(d,n,h,z,m,r,A,V,lo,hi,sign,log=None,extra=0):
    vv=values(d,n,n,h)
    assert vv and h<m<=n+extra and h<r<=n+extra
    X,g,p,_=vv
    A=I(A)
    V=I(V)
    if not h-1<A or not A<h:return None
    obj=residual(d,h,p,m,r,A,V,lo,hi,sign)
    if obj is None:return None
    for mm,tup in zip((m,r),obj[:2]):
        for strategy in (tight,gradient,offset):
            if curve(mm,h,None,g,p,I(1),z,log,moment=tup,fine=strategy) is not None:break
            if log and log[-1][0] in ('curve','spectral','integer failure'):return None
        else:return None
    return obj


def float_c(m,h,a,v):
    j=h-1
    D=(m-1)/m*(a-j*m/(m-1))**2+j*(m-h)/(m-1)
    return j*(m-h)*v*v/(m*D)


def spectral(m,h,A,B,g,end):
    # These numerical quantities only select candidate parameters.
    import numpy as np
    j=h-1
    U=np.unique(np.r_[np.linspace(-.999,end,23),
                       np.linspace(-.12,.12,15),-.02,-.01,0.,.01,.02,end])
    U=U[U<=end]
    G=g+(g-1)*U
    L=1-U*U/G
    M=1+U-L
    y=A[:,None]/m
    v=B[:,None]/m
    w=np.sqrt((y-j/(m-1))**2+j*(m-h)/(m*(m-1)**2))
    w1=(y-j/(m-1))*v/w
    Y=y*L+v*M
    W=w*L+w1*M
    D=Y*(1-Y)+W*W
    R=W*W/np.maximum(D,1e-10)
    Rm=np.max(R,axis=1)
    Q=1-(m-1)*Rm[:,None]-R
    shape=4*Q*(1-Q)-(W/np.maximum(D,1e-10))**2
    P=Y*m
    ip=P*(1-Y)-m*(m-1)*W*W-(P-np.floor(P))*(np.ceil(P)-P)
    quality=np.minimum.reduce([np.minimum(Y-abs(W),1-Y-abs(W))[:,-1],
        .25*np.minimum(shape[:,0],shape[:,-1]),.15*(1-m*Rm),
        np.min(ip[:,np.abs(U)>.004],axis=1),A-j,h-A])
    valid=(quality>1e-8)&np.all((Y>=abs(W))&(Y+abs(W)<=1),axis=1)
    return quality,valid


def proposals(d,n,h,z,points=30,extra=0):
    import numpy as np
    X,g,p,_=values(d,n,n,h)
    j=h-1
    g=float(g)
    p=float(p)
    D=j*h/(d-2*h+1)
    v=p+D
    c=j*(h+2*D)
    end=2*float(z)/(1-g)-1
    ds=np.unique(np.r_[np.linspace(-.2,.2,23),np.linspace(-.035,.035,15),
                        -.006,-.003,-.001,0.,.001,.003,.006])
    dv=np.unique(np.r_[np.linspace(-.9,.9,35),np.linspace(-.10,.10,21),
                        -.003,-.001,.001,.003])
    A,V=np.meshgrid(p+ds,v+dv)
    A,V=np.round(A.ravel(),7),np.round(V.ravel(),7)
    valid=(A>j)&(A<h)&(V>0)
    A,V=A[valid],V[valid]
    picks=[]
    for m in range(n+extra,max(h,n-4),-1):
        q,idx=spectral(m,h,A,V,g,end)
        if not idx.any():continue
        Y,B,Q=A[idx],V[idx],q[idx]
        C=float_c(m,h,Y,B)
        for r in range(n+extra,max(h,n-3),-1):
            def diag(t):
                a,b=p+t*(p-Y),v+t*(v-B)
                return c+t*(c-C)-float_c(r,h,a,b)
            l0=0.
            prev=diag(l0)
            for k in range(9):
                h0=2**(k-5)
                nxt=diag(h0)
                hit=prev*nxt<0
                if hit.any():
                    lo=np.zeros(len(Y))+l0
                    hi=np.zeros(len(Y))+h0
                    for it in range(22):
                        t=(hi+lo)/2
                        same=diag(t)*prev>0
                        lo[same]=t[same]
                        hi[~same]=t[~same]
                    t=lo[hit]
                    yy,vv=Y[hit],B[hit]
                    a,b=p+t*(p-yy),v+t*(v-vv)
                    quality,inside=spectral(r,h,a,b,g,end)
                    for i in np.where(inside)[0]:
                        score=min(Q[hit][i],quality[i])
                        picks.append((float(score),m,r,float(yy[i]),float(vv[i]),l0,h0,
                                      1 if prev[hit][i]<0 else -1))
                prev=nxt
                l0=h0
    for score,m,r,a,v,lo,hi,sign in sorted(picks,reverse=True)[:points]:
        yield (m,r,F(round(a*1e7),10**7),F(round(v*1e7),10**7),F(lo),F(hi),sign)


def find(d,n,z,extra=0):
    h=choose(d,n)
    if h>=n:return None
    for rec in proposals(d,n,h,z,extra=extra):
        log=[]
        if precise(d,n,h,z,*rec,log=log,extra=extra) is not None:
            return (d,n,h,z,*rec)
    return None


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    extra=int('--shape-plus-one' in sys.argv)
    if extra:sys.argv.remove('--shape-plus-one')
    for row in sys.argv[1:]:
        d,n,z=row.split(',')
        obj=find(int(d),int(n),F(z),extra)
        print(row,'-',','.join(map(str,obj)) if obj else 'none',flush=True)
