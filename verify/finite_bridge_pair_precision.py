"""Vectorized search in one affine covariance multiplier."""
import numpy as np
from finite_bridge_pad_cov import rotate,quality


def sweep(V,h,B,T,L,betas,offset=None):
    delta=T*(L-1)/(L*(T-1))
    if offset is None:offset=(0,0,0)
    r,s,b=[(B[i,j]*betas+off-(1-delta)*h[i]*h[j])/delta
           for (i,j),off in zip(((0,0),(0,1),(1,1)),offset)]
    valid=(b>0)&(s*s>b*r)
    out=np.full(len(betas),1.e6)
    if not valid.any():return out
    r,s,b=(x[valid,None,None] for x in (r,s,b))
    C=s/np.sqrt(b)
    Y=(T/L)*(h@V)
    W=(T/L)*(C*V[0]+np.sqrt(b)*V[1])
    Z=(T/L)*np.sqrt(C*C-r)*V[0]
    center=.2
    reach=.76
    for _ in range(4):
        pts=np.clip(center+reach*np.linspace(-1,1,23)[None,:,None],-.965,.965)
        y=np.maximum(*[quality(x,c,L) for x,c in rotate(Y,W,Z,pts)])
        rows=np.arange(y.shape[0])
        pos=np.argmin(y,axis=1)
        center=np.broadcast_to(pts,y.shape+(1,))[rows,pos,None,:]
        reach*=.14
    out[valid]=y[rows,pos]
    return out


def tune(V,h,B,X,k,T,n,opts,update,slopes):
    center=k*h@X
    cache={}
    best=None
    for js in opts:
        for j in js:
            if j in cache:continue
            hh,BB=update(j)
            L=min(T-1,n-j)
            if L<2:return
            cache[j]=sweep(V,hh,BB,T,L,1+slopes*(j-center))
        total=np.maximum.reduce([cache[j] for j in js])
        i=np.argmin(total)
        record=(float(total[i]),float(slopes[i]),js,[float(cache[j][i]) for j in js])
        if best is None or record[0]<best[0]:best=record
        if record[0]<-.0001:break
    return best


def probe(d,n,add,dt,du,shift):
    from finite_bridge_pair_limits import setup,variant,hints,pieces,solve_layer
    rec,_,_=setup(d,n)
    z=float(hints()[d,n])-shift/10000
    t=float(rec[5])+dt/1000
    u=t+du/1000
    aa,bb=pieces(t,u,z)
    m,n,t,S,f,p,c,D=variant(rec,u,t,add,aa)
    V=f(np.linspace(1.e-7,t,31))
    h=np.array([1.,0.])
    B=S@S
    X=f(u)*aa
    for k in (1,2,3,4,6,8,10,12,14):
        data=solve_layer(h,B,X,k)
        if not data:break
        best=tune(V,h,B,X,k,m-k,n,*data,np.linspace(-.205,.02,91))
        print(d,n,add,dt,du,shift,k,best,flush=True)


if __name__=='__main__':
    import sys
    for case in sys.argv[1:]:probe(*map(int,case.split(',')))
