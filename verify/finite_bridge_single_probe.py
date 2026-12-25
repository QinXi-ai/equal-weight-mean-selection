"""Search the tangent envelope with one exceptional profile."""
import sys
import numpy as np
from scipy.optimize import linprog
from finite_bridge_pad_cov import source,basics,decompose,rotate,quality


def params(rec,z,add,cut=None):
    d,n,h,H,_,t,tool=rec
    if cut is not None:t=cut
    t=float(t)
    m=n+add
    S,F=basics(d,n,h,m)
    lift=1/(1-((z-t)/t)**2/(1-2*z))
    V=lift*F(z)
    p=V[0]
    c=S@V
    D=p*(1-p)+c@c
    if D<=0:return
    return (m,n,t,S,F,p,c,D)


def one(info,k):
    m,n,t,S,F,p,c,D=info
    if m-k<=1 or p>=1 or p<=0 or D<=k*(c@c):return
    q=1-p
    lag=D-k*(c@c)
    variance=k*lag
    B=np.eye(2)+k*np.outer(c,c)/lag
    def conditional(j):
        # j successes among k high prototypes.
        h=np.array([1.,0.])+(S@c)*(k*p-j)/lag
        return h,S@B@S
    return k*p,variance,conditional


def score(info,k,j,grid=120,detail=False):
    m,n,t,S,F,p,c,D=info
    mean,var,cond=one(info,k)
    M=m-k
    N=min(n-j,M-1)
    if N<2:return
    V=F(np.linspace(1.e-7,t,grid))
    h,B=cond(j)
    variants=[]
    for num in range(N,max(1,N-3),-1):
        def test(beta):
            data=decompose(V,h,B*beta,M,num)
            if data is None:return 1.e8,None
            ts=np.linspace(-.15,.88,56)[:,None]
            vals=np.maximum(*[quality(a,b,num) for a,b in rotate(*data,ts)])
            idx=np.argmin(vals)
            return vals[idx],float(ts[idx,0])
        r0=t0=None
        for trial in (.995,1.005,.95,.90,.8,.6,.4,.2,.1):
            r0,t0=test(trial)
            if r0<0:break
        if r0 is None or r0>=0:continue
        lo=trial
        hi=1.4
        for _ in range(11):
            mid=(lo+hi)/2
            a,b=test(mid)
            if a<0:lo,t0=mid,b
            else:hi=mid
        variants.append((lo,num,t0))
    return max(variants) if variants else None


def probe(rec,z,add,k,detail=False,cut=None):
    info=params(rec,z,add,cut)
    if not info:return
    test=one(info,k)
    if not test:return
    mean,var,cond=test
    count=np.arange(max(0,int(mean)-5),min(k,int(mean)+5)+1)
    parts=[score(info,k,int(j)) for j in count]
    cap=np.array([u[0] if u else 0 for u in parts])
    sol=linprog(-cap,A_eq=np.stack((np.ones(len(count)),count-mean,(count-mean)**2)),
          b_eq=[1,0,var],bounds=[(0,None) if u else (0,0) for u in parts],method='highs')
    if detail:
        print('k',k,'mean',round(float(mean),5),'var',round(float(var),5),
              'caps',[round(float(x),4) for x in cap],'sol',
              round(-sol.fun,6) if sol.success else '-',flush=True)
    return -float(sol.fun) if sol.success else None


def assess(d,n,z,ks,full=False):
    rec=source(d,n)
    print(d,n,z,'cut',float(rec[5]),flush=True)
    for add in range(1,16):
        info=params(rec,z,add)
        if not info:continue
        m,n,t,S,F,p,c,D=info
        if p>=1 or min(p,1-p)**2 < c@c:continue
        res=[probe(rec,z,add,k,full) for k in ks]
        print('add',add,'p',round(float(p),5),'nmax',round(float(D/(c@c)),3),
              [round(v,5) if v else None for v in res],flush=True)
        if add>=10:break


if __name__=='__main__':
    for item in sys.argv[1:]:
        d,n,z=item.split(',')
        assess(int(d),int(n),float(z),[1,2,5,10,15],True)
