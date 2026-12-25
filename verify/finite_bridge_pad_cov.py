"""Screen a two-dimensional regression after exposing the high labels."""
import sys
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize_scalar
from finite_bridge_pad_scan import quality,source,values


@lru_cache(maxsize=4096)
def basics(d,n,h,m):
    X,g,p,_=values(d,n,n,h)
    b=float(X)/d
    alpha=1+b/n
    ell=d*(m-1)*alpha/(m*(d-1))
    basis=np.diag([np.sqrt(1-1/ell),1/np.sqrt(ell)])
    def features(x):
        U=(d/m)*x*(b-alpha*x)/(1-2*x)
        V=(d/m)*x*(alpha-b-alpha*x)/(1-2*x)
        return np.stack((U,V))
    return basis,features


def decompose(V,h,A,m,n):
    ell=m*(n-1)/(n*(m-1))
    H=(A-(1-ell)*np.outer(h,h))/ell
    a=H[0,0]
    if H[1,1]<=0:return
    c=H[0,1]/np.sqrt(H[1,1])
    if c*c<=a:return
    U=m/n*(h@V)
    W=m/n*(c*V[0]+np.sqrt(H[1,1])*V[1])
    Z=m/n*np.sqrt(c*c-a)*V[0]
    return U,W,Z


def rotate(U,W,Z,t,rho=0.,f=1.,w=0.):
    s=1/np.sqrt(1-t*t)
    C=s*(W-t*Z)
    P=s*(Z-t*W)/np.sqrt(1-rho*rho)
    co,si=(1-w*w)/(1+w*w),2*w/(1+w*w)
    return [(U+xi*P,(co+xi*si)*C+rho*(xi*co-si)*P) for xi in (f,-1/f)]


def screen(d,n,z,add,k=1,high=None):
    rec=source(d,n)
    d,n,h,H,_,cut,tool=rec
    if high is None:high=z
    m=n+add
    S,F=basics(d,n,h,m)
    v=F(high)
    p=v[0]
    c=S@v
    q=1-p
    den=p*q+c@c
    if min(p,q)<=np.linalg.norm(c):return
    V=F(np.linspace(1.e-8,float(cut),513))
    B=np.linalg.inv(np.eye(2)-k*np.outer(c,c)/den)
    if min(np.linalg.eigvalsh(B))<=0:return
    L=n-k
    YH=F(np.linspace(float(cut),float(z),150))
    U=YH[0]
    gap=(1-U)-np.linalg.norm(S@YH,axis=0)
    if min(gap)<0:return
    outs=[]
    for omit in [0,1]:
        X=(B@c)*(omit-q*k)/den
        h0=np.array([1.,0.])+S@X
        def go(beta):
            coeff=decompose(V,h0,beta*S@B@S,m-k,L)
            if coeff is None:return np.inf,None
            t=np.linspace(-.1,.8,151)[:,None]
            vals=np.maximum(*[quality(a,b,L) for a,b in rotate(*coeff,t)])
            j=np.argmin(vals)
            return vals[j],t[j,0]
        v,t=go(1.)
        lo,hi=.6,1.3
        for _ in range(12):
            mid=(lo+hi)/2
            if go(mid)[0]<0:lo=mid
            else:hi=mid
        outs.append((round(float(v),6),round(float(t),5) if t is not None else None,round(lo,6)))
    print(d,n,z,add,k,round(high,6),round(q,5),*outs,
          round(p*outs[0][-1]+q*outs[1][-1]-1,6),flush=True)


if __name__=='__main__':
    for item in sys.argv[1:]:
        d,n,z=item.split(',')
        for add in range(1,5):
            for k in [1,5,12]:
                screen(int(d),int(n),float(z),add,k)
