"""Explore rotated candidate mixtures on the d+1-n branch, no certificates."""
from fractions import Fraction as F
import sys
import numpy as np
from scipy.optimize import minimize_scalar,minimize
from finite_bridge_twin import choose,baseline,load_bands


def targets(lo,hi,source):
    base=baseline(source)
    for d,l,r in load_bands('remaining_v4.csv'):
        if not lo<=d<=hi:continue
        for n in range(l,r+1):
            if choose(d,n)!=n:continue
            if any(a<=n and (b is None or n<=b) for a,b in base.get(d,())):continue
            yield d,n


def curve(d,n,m):
    b=(d+1-n)/d
    alpha=1+b/n
    lam=d*(m-1)*alpha/(m*(d-1))
    g=np.sqrt(1-lam)
    def evaluate(x,t,rho=0.,factor=1.):
        P=(d/m)*x*(b-alpha*x)/(1-2*x)
        Z=(d/m)*x*(alpha-b-alpha*x)/(1-2*x)
        scale=1/np.sqrt(lam*(1-t*t))
        W=(Z-t*g*P)*scale
        V=(g*P-t*Z)*scale/np.sqrt(1-rho*rho)
        return ((P+V*factor,W+rho*V*factor),(P-V/factor,W-rho*V/factor))
    return evaluate


def metric(pair,m):
    p,c=pair
    D=p*(1-p)+c*c
    R=c*c/np.maximum(1e-15,D)
    r=c/np.maximum(1e-15,D)
    C=np.max(R)*(m-1)
    bad=np.max(C+R-(1+np.sqrt(np.maximum(0,1-r*r)))/2)
    return max(bad,np.max(np.abs(c)-p)-.0001,np.max(np.abs(c)+p-1))


def caps(d,n,steps=1601):
    m=n
    fun=curve(d,n,m)
    y=np.linspace(1e-7,min(.48,1.12*n/d),steps)
    lam=d*(n-1)*(1+(d+1-n)/(d*n))/(n*(d-1))
    t0=np.sqrt(n*(1-lam))
    t,rho=np.meshgrid(t0*np.linspace(.03,1.8,48),np.linspace(-.2,.25,7))
    t=t.ravel()[:,None]
    rho=rho.ravel()[:,None]
    nr=len(t)
    quality=np.ones(nr,dtype=int)*len(y)
    physical=quality.copy()
    reserves=[]
    for p,c in fun(y,t,rho):
        D=p*(1-p)+c*c
        R=c*c/np.maximum(1e-10,D)
        r=c/np.maximum(1e-10,D)
        R0=np.maximum.accumulate(R,axis=1)
        bound=(1+np.sqrt(np.maximum(0,1-r*r)))/2-R
        margin=np.minimum.accumulate(bound,axis=1)-(n-1)*R0
        good=np.minimum.accumulate((np.abs(c)<p)&(np.abs(c)<1-p),axis=1)
        physical=np.minimum(physical,good.sum(axis=1))
        quality=np.minimum(quality,((margin>2e-6)&good).sum(axis=1))
        reserves.append(R0)
    for j in np.argsort(-quality):
        if quality[j]<=1:break
        i=quality[j]-1
        yield (float(y[i]),float(t[j,0]),float(rho[j,0]),
               [float(r[j,i]) for r in reserves],float(y[physical[j]-1]))


def find(d,n,detail=True):
    m=n
    fun=curve(d,n,m)
    grid=np.linspace(1e-6,.9*n/d,1009)
    def center(t):
        v=[]
        for p,c in fun(grid,t):
            r=c*c/(p*(1-p)+c*c)
            j=np.argmax(r)
            v.append((float(m*r[j]),float(grid[j])))
        return max(v)
    opt=minimize_scalar(lambda t:center(t)[0],bounds=(-.7,.7),method='bounded')
    t=float(opt.x)
    score,x0=center(t)
    y=np.linspace(1e-6,1.2*x0,1201)
    def goal(z):
        tt,rr=z
        if abs(tt)>.95 or abs(rr)>.9:return 5
        return max(metric(pair,m) for pair in fun(y,tt,rr))
    opt=minimize(goal,[t,0],method='Nelder-Mead',options={'xatol':1e-6,'fatol':1e-10})
    if detail:print(d,n,round(x0,6),round(t,6),round(score,6),round(goal([t,0]),7),
         round(float(opt.fun),7),[round(float(v),6) for v in opt.x],flush=True)
    return x0,opt


if __name__=='__main__':
    rows=list(targets(32,728,'finite_bridge_complete_17.csv'))
    if '--caps' in sys.argv:
        from universal_geom_min_guard import Guard,I
        for d,n in rows[::17]:
            z,t,rho,R,zmax=next(caps(d,n))
            g=Guard(d,n,I(d+1-n))
            mode=g.certify(F(int(z*10**8),10**8),depth=14)
            print(d,n,round(z,5),round(zmax,5),round(t,4),round(rho,4),mode,flush=True)
    else:
        for d,n in rows[::17]:find(d,n)
