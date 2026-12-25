"""Numerical search for two successive exceptional types on one candidate set."""
from functools import lru_cache
from itertools import combinations
import sys
import numpy as np

from finite_bridge_single_scan import source,quality,rotate,decompose,support
from finite_bridge_single_ratio_scan import variant
from finite_bridge_slide import hints


def pieces(t,u,z):
    # Inner vertex is on the tangent at t. The upper vertex is v(z)
    # when the inner vertex is below the tangent at z.
    s=min(z,t*u/(2*t-u)) if u<2*t else z
    if not t<u<z<.5 or (u-t)**2>=t*t*(1-2*u) or (z-s)**2>=s*s*(1-2*z):return
    return 1/(1-(u-t)**2/(t*t*(1-2*u))),1/(1-(z-s)**2/(s*s*(1-2*z)))


def homogeneous(rec,z,t,u,add,top=12):
    ll=pieces(t,u,z)
    if not ll:return 0
    data=[variant(rec,v,t,add,c) for v,c in zip((u,z),ll)]
    if not all(data):return 0
    for k in range(1,top+1):
        if not all(support(info,k) for info in data):return k-1
    return top


def variants(d,n,z=None,top=12):
    rec=source(d,n)
    if not z:z=float(hints()[d,n])
    t0=float(rec[5])
    found=[]
    for delta in (.0,-.008,-.016,-.024,-.032,-.04,.006,.012,.018):
        t=t0+delta
        if not 0<t<z:continue
        best=None
        for step in (.045,.04,.05,.035,.055,.06,.03,.065,.07):
            u=t+step
            if u>=z:continue
            for ratio in (.55,.62,.48,.69,.42,.76,.36,.84,.95):
                add=round(ratio*n)
                if n+add>=d:continue
                k=homogeneous(rec,z,t,u,add,top)
                if k:
                    option=round(k/(n+add),6),k,add,round(delta,5),round(step,5)
                    found.append(option)
                    best=max(best,option) if best else option
            if best and best[1]>=top:break
        if best and best[1]>=top and len(found)>=3:break
    return sorted(found,reverse=True)


def integer_sets(k,p,v):
    if k==1:return [(0,1)]
    options=[]
    for a,b,c in combinations(range(max(0,int(p)-4),min(k,int(p)+4)+1),3):
        if a<p<c and (p-a)*(c-p)>v+1.e-9 and min((p-a)*(p-b),(p-b)*(p-c))+v>1.e-9:
            options.append((a,b,c))
    return sorted(options,key=lambda x:(max(abs(a-p) for a in x),x[-1]-x[0]))


def solve_layer(h,B,V,k):
    p=h@V
    G=B@V
    D=p*(1-p)-(k-1)*(G@V)
    if not 0<p<1 or D<=1.e-10:return
    opts=integer_sets(k,k*p,k*D)
    if not opts:return
    return opts,lambda j:(h+(k*p-j)*G/D,B+(k/D)*np.outer(G,G))


def low(V,h,B,T,L):
    if L<2:return
    for count in range(L,max(1,L-3),-1):
        data=decompose(V,h,B,T,count)
        if data is None:continue
        center=.18
        width=.78
        for it in range(3):
            ts=np.linspace(max(-.945,center-width),min(.946,center+width),35)[:,None]
            vals=np.maximum(*[quality(a,b,count) for a,b in rotate(*data,ts)])
            index=np.argmin(vals)
            val=float(vals[index])
            center=float(ts[index,0])
            if val<-.0007 or (it==2 and val<-.00004):return count,center
            if val>max(.025,width):break
            width/=13


def solve_rec(seq,h,B,V,T,remaining,flexible=False,hard=False):
    if not seq:return low(V,h,B,T,min(T-1,remaining))
    X,k=seq[0]
    a=solve_layer(h,B,X,k)
    if not a:return
    opts,update=a
    cache={}
    for js in opts:
        for j in js:
            if j not in cache:cache[j]=solve_rec(seq[1:],*update(j),V,T,remaining-j,flexible,hard)
            if not cache[j]:break
        else:return tuple((j,cache[j]) for j in js)
    if flexible and len(seq)==1:
        center=k*(h@X)
        slopes=(-.012,.012,-.015,-.025,.025,-.04,-.05,-.045,-.055,.04,-.06,.06,-.095,.095,-.16,.16,-.24,.24,
                -.0425,-.0475,-.0375,-.0525,-.0575,-.035,-.065,-.0725,-.08)
        if k<=3:
            slopes+=(-.018,-.02,-.009,-.0165,-.0135,-.0215,-.007,-.005,
                     -.003,-.001,.004,.008,.016,.021,-.028,-.032,-.036,-.07)
        for slope in slopes:
            cache={}
            for js in opts:
                for j in js:
                    factor=1+slope*(j-center)
                    if factor<=0:break
                    if j not in cache:
                        hh,BB=update(j)
                        cache[j]=low(V,hh,BB*factor,T,min(T-1,remaining-j))
                    if not cache[j]:break
                else:return tuple((j,cache[j],slope) for j in js)
        from finite_bridge_pair_matrices import matrix
        result=matrix(V,h,B,X,k,T,remaining,opts,update)
        if result or not hard:return result
        from finite_bridge_pair_smooth import search
        return search(V,h,B,X,k,T,remaining,opts,update)


def mixed(rec,z,t,u,add,top,simultaneous=False,flexible=False,failures=None,subcap=None,adaptive=False):
    aa,bb=pieces(t,u,z)
    m,n,t,S,f,*_=variant(rec,u,t,add,aa)
    h=np.array([1.,0.])
    B=S@S
    V=f(np.linspace(1.e-7,t,103))
    X=aa*f(u)
    Y=bb*f(z)
    for K in range(1,top+1):
        row=[]
        for k in (range(K,-1,-1) if adaptive else range(K+1)):
            if subcap is not None and K-k>subcap:
                row.append(())
                continue
            seq=[(a,b) for a,b in ((X,k),(Y,K-k)) if b]
            parts=solve_rec(seq,h,B,V,m-K,n)
            rev=0
            if not parts and len(seq)==2:
                parts=solve_rec(seq[::-1],h,B,V,m-K,n)
                rev=1
            if not parts and simultaneous and len(seq)==2:
                from finite_bridge_joint_pair import search
                parts=search(h,B,(X,Y),(k,K-k),V,m-K,n)
                rev=2
            if not parts and simultaneous and flexible and len(seq)==2:
                from finite_bridge_joint_pair import variable
                parts=variable(h,B,(X,Y),(k,K-k),V,m-K,n)
                rev=3
            if not parts and flexible:
                parts=solve_rec(seq,h,B,V,m-K,n,True)
                rev=0
                if not parts and len(seq)==2:
                    parts=solve_rec(seq[::-1],h,B,V,m-K,n,True)
                    rev=1
            if not parts and flexible:
                parts=solve_rec(seq,h,B,V,m-K,n,True,True)
                rev=0
                if not parts and len(seq)==2:
                    parts=solve_rec(seq[::-1],h,B,V,m-K,n,True,True)
                    rev=1
            if not parts:
                if failures is not None:failures.append((K,k))
                if adaptive and K-k>1:
                    subcap=K-k-1
                    row.append(())
                    continue
                return
            row.append((rev,parts))
        if adaptive:row.reverse()
        yield tuple(row)


if __name__=='__main__':
    for case in sys.argv[1:]:
        d,n=map(int,case.split(','))
        opts=variants(d,n,top=9)
        print(d,n,opts[:5],flush=True)
        rec=source(d,n)
        z=float(hints()[d,n])
        for r,k,add,delta,step in opts[:3]:
            t=float(rec[5])+delta
            levels=len(list(mixed(rec,z,t,t+step,add,k)))
            print('mixed',d,n,add,delta,step,levels,flush=True)
            if levels==k:break
