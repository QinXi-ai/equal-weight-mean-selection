"""Explore a larger initial uniform sample and compression only among lows."""
from fractions import Fraction as F
from functools import lru_cache
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from finite_bridge_condition_scan import calc
from finite_bridge_atomic_rows import shapes
from finite_bridge_regression import parameters
from finite_bridge_twin import values


def rank_two(d,n,h,m,angle=0.,ratio=1.):
    X,g,p,_=values(d,n,n,h)
    b=float(X)/d
    alpha=1+b/n
    ell=d*(m-1)*alpha/(m*(d-1))
    if not ell>1:return
    def means(x):
        U=(d/m)*x*(b-alpha*x)/(1-2*x)
        V=(d/m)*x*(alpha-b-alpha*x)/(1-2*x)
        return U,np.sqrt(1-1/ell)*U,V/np.sqrt(ell)
    star=h/(float(X)+h)
    a,c,w=means(star)
    theta=np.arctan2(c,w)+angle
    co,si=np.cos(theta),np.sin(theta)
    def curves(x):
        U,C,W=means(x)
        return [(U,(co-xi*si)*W+(si+xi*co)*C) for xi in (ratio,-1/ratio)]
    return star,curves


@lru_cache(maxsize=4096)
def source(d,n):
    i=1 if d<=100 else 2
    for v in ('atomic','closed'):
        for rec in shapes(f'finite_bridge_{v}_shapes_{i}.csv'):
            if rec[:2]==(d,n):return rec
    raise KeyError((d,n))


def quality(p,c,m):
    D=p*(1-p)+c*c
    R=c*c/np.maximum(D,1e-11)
    r=c/np.maximum(D,1e-11)
    R0=np.max(R,axis=-1,keepdims=True)
    m0=np.max((m-1)*R0+R-(1+np.sqrt(np.maximum(0,1-r*r)))/2,axis=-1)
    bound=np.maximum(np.max(np.abs(c)+p-1,axis=-1),
                     np.max((np.abs(c)-p)/np.maximum(1.e-10,p),axis=-1))
    return np.maximum(m0,bound)


def lifted(Y,W,m,n,x,beta,t,rho=0.,f=1.,w=0.):
    ell=m*(n-1)/(n*(m-1))
    g=np.sqrt(1-ell)
    u=(m/n)*(Y+x*W)
    v=(m/n)*np.sqrt(beta)*W
    s=1/np.sqrt(ell*(1-t*t))
    A=s*(v-t*g*u)
    B=s*(g*u-t*v)/np.sqrt(1-rho*rho)
    co=(1-w*w)/(1+w*w)
    si=2*w/(1+w*w)
    return [(u+xi*B,(co+xi*si)*A+rho*(xi*co-si)*B) for xi in (f,-1/f)]


def show(d,n,z,top=4,angle=0.,ratio=1.):
    rec=source(d,n)
    d,n,h,H,_,cut,tool=rec
    print(d,n,h,H,float(cut),z,flush=True)
    for add in range(1,top+1):
        m=n+add
        star,curve=rank_two(d,n,h,m,angle,ratio)
        for idx in range(2):probe(d,n,m,z,cut,star,lambda x:curve(x)[idx])


def probe(d,n,m,z,cut,star,fun):
        add=m-n
        p,c=fun(np.linspace(float(cut),z,251))
        Y,W=fun(np.linspace(1e-8,float(cut),501))
        D=p*(1-p)+c*c
        Q=max(c*c/D)
        M=max(c*(1-p)/D)
        P=max(c*p/D)
        print('add',add,'p,c,Q,M,P',*[round(float(v),5) for v in
                (p[-1],c[-1],Q,M,P)],flush=True)
        if p[-1]+abs(c[-1])>=1 or min(c)<0:return
        for k in [1,2,4,8,12,16]:
            if k>=n-1 or k*Q>.75:continue
            lo,hi=-k*M/(1-k*Q),min(k,3)*P/(1-k*Q)
            ell=(m-k)*(n-k-1)/((n-k)*(m-k-1))
            pc,wc=fun(star)
            center=np.sqrt(1-ell)*pc/wc
            t=np.linspace(-.05,min(.85,center+.25),101)[:,None]
            def scan(x,beta):
                values=[quality(a,b,n-k) for a,b in lifted(Y,W,m-k,n-k,x,beta,t)]
                ev=np.maximum(*values)
                j=np.argmin(ev)
                return round(float(t[j,0]),4),round(float(ev[j]),5)
            print(' k',k,'0',scan(0,1/(1-k*Q)),'-',scan(lo,1/(1-k*Q)),
                   '+',scan(hi,.1),flush=True)


if __name__=='__main__':
    for item in sys.argv[1:]:
        d,n,z=item.split(',')
        show(int(d),int(n),float(z))
