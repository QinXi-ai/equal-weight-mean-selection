"""Numerical proposals only. Orthogonally turn the two negative factors."""
import sys
import numpy as np
from scipy.optimize import minimize
from finite_bridge_branch_scan import caps


def family(d,n,b=None):
    if b is None:b=(d+1-n)/d
    alpha=1+b/n
    ell=d*(n-1)*alpha/(n*(d-1))
    gap=np.sqrt(1-ell)
    def evaluate(y,t,rho,f,w):
        u=d/n*y*(b-alpha*y)/(1-2*y)
        v=d/n*y*(alpha-b-alpha*y)/(1-2*y)
        s=1/np.sqrt(ell*(1-t*t))
        W=s*(v-t*gap*u)
        Z=s*(gap*u-t*v)/np.sqrt(1-rho*rho)
        co=(1-w*w)/(1+w*w)
        si=2*w/(1+w*w)
        return [(u+xi*Z,(co+xi*si)*W+rho*(xi*co-si)*Z) for xi in (f,-1/f)]
    return evaluate


def solve(d,n,reg=0,detail=False):
    fun=family(d,n)
    init=next(caps(d,n,360),None)
    if not init:return
    z0,t0,r0,U0,q0=init
    lim=((.1,min(1.04,.49*d/n)),(-.9,.9),(-.995,.995),(-2.8,2.8),
         (-.9,.9),(.4,.999999),(.4,.999999))
    def cond(v,grid):
        z,t,rho,logf,w,S,T=v
        vals=[]
        for (p,c),cap in zip(fun(grid*z*n/d,t,rho,np.exp(logf),w),(S,T)):
            D=np.maximum(1.e-12,p*(1-p)+c*c)
            R=c*c/D
            v0=cap*(n-1)/n+R
            if reg:v0=np.maximum(.5,v0-reg*np.maximum(0,cap/n-R))
            vals.extend(((p-np.abs(c))/grid,1-p-np.abs(c),cap-n*R,
                         4*v0*(1-v0)-(c/D)**2))
        return np.concatenate(vals)
    full=np.linspace(1.e-6,1.,4097)
    winner=None
    for lf in (0.,-1.4,1.4):
        x0=np.array([z0*d/n,t0,r0,lf,0.,*[n*r for r in U0]])
        grid=np.linspace(1.e-5,1.,43)
        for it in range(5):
            result=minimize(lambda v:-v[0],x0,method='SLSQP',bounds=lim,
                            constraints=[{'type':'ineq','fun':lambda v:cond(v,grid)-1e-5}],
                            options={'maxiter':32,'ftol':1e-10})
            x0=result.x
            checks=cond(x0,full).reshape((-1,len(full)))
            if checks.min()>2e-6:
                if winner is None or x0[0]>winner[0]:winner=x0.copy()
                break
            if np.min(cond(x0,grid))<-.001:break
            grid=np.unique(np.r_[grid,full[checks.argmin(axis=1)]])
    if detail:
        print(d,n,reg,round(z0,6),round(q0,6),[round(float(v),7) for v in
              (winner[0]*n/d,*winner[1:])] if winner is not None else None,flush=True)
    if winner is None:return
    z,t,rho,logf,w=winner[:5]
    return (z*n/d,t,rho,np.exp(logf),w)


def proposal(d,n):
    from fractions import Fraction as F
    from finite_bridge_branch import rankcap,verify
    params=solve(d,n)
    if params is None:return
    z,t,rho,f,w=[F(round(float(x)*10**10),10**10) for x in params]
    grid=np.linspace(1e-9,float(z),8193)
    pair=family(d,n)(grid,float(t),float(rho),float(f),float(w))
    R,S=(rankcap(p,c,0,1) for p,c in pair)
    rec=(d,n,z,t,rho,f,R,S,w)
    try:verify(rec)
    except AssertionError:return
    return rec


if __name__=='__main__':
    for cell in sys.argv[1:]:
        d,n=map(int,cell.split(','))
        for reg in [0,6,12]:solve(d,n,reg,True)
