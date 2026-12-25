"""Direct regression on a group of exceptional candidate positions.

Remaining one-dimensional shifts are split into closed intervals. At each
endpoint the same conditional scale satisfies the signed rank-one test.
A quadratic lower bound on these piecewise scales only uses two moments.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
import sys
from finite_bridge_condition import (parameters,inner,gram,shapes,low,high,I,
    mul,proves,plus,times,Joint,Minimum,sparse,sequence,outer,endpoint)


def argmax_quad(a,b,c,l,r):
    assert c>=0 and l<=r
    x=min(max(b/(2*c),l),r) if c else (l if b<0 else r)
    return a+b*x-c*x*x


def support(k,Q,M,P,qmax):
    assert k>=1 and 0<Q and k*Q<=F(1,2)
    width=2 if k>2 and k*qmax<=1 else k
    return -k*M/(1-k*Q),width*P/(1-k*Q),k*Q/(1-k*Q)


def high_bounds(obj,cut,z,M,P,qmax):
    _,g,ss,y,dy,w,dw=obj
    G,U,A,C,N,H=gram(g,y,dy,w,dw)
    Y=mul(A,U)
    q=plus(G,times(-1,Y))
    a=low(2*cut/(1-g)-1)
    b=high(2*z/(1-g)-1)
    # M >= r(1-Y), P >= rY. Require positive W on the high segment.
    return (min(M,P,qmax)>0 and proves(C,a,b) and
            proves(plus(times(M,H),times(-1,mul(C,q))),a,b,18) and
            proves(plus(times(P,H),times(-1,mul(C,Y))),a,b,18) and
            proves(plus(times(qmax,G),times(-1,q)),a,b,18))


@lru_cache(maxsize=512)
def verify(rec,cert):
    d,n,h,H,m,z0,tool=rec
    assert 3<=H and H in (h,h-1) and h<m<=min(n,d-1) and inner(*rec)
    z,R,Q,M,P,qmax,groups=cert
    K=len(groups)
    assert 1<=K<m and z0<z<F(1,2)
    obj=parameters(d,n,h,H,m)
    assert sparse(H,*obj[2],z,refresh=True)
    assert outer(obj,m,z0,z,R,Q,K)
    assert high_bounds(obj,z0,z,M,P,qmax)
    for k,(a,b,c,segments) in enumerate(groups,1):
        l,r,Gamma=support(k,Q,M,P,qmax)
        assert a>=1+(1+c)*Gamma and c>=0 and segments
        for hi,beta,Rl,Rh in segments:
            assert l<hi<=r and beta>0
            assert beta>=argmax_quad(a,b,c,l,hi)
            assert endpoint(obj,z0,m-k+1,l,beta,Rl)
            assert endpoint(obj,z0,m-k+1,hi,beta,Rh)
            l=hi
        assert l==r
    return obj[0]


def up(v,eps=2e-8):
    return F(int((float(v)+eps)*10**10)+1,10**10)


def rankcap(Y,W,x,beta):
    import numpy as np
    P=Y+float(x)*W
    R=float(beta)*W*W/(P*(1-P)+float(beta)*W*W)
    j=int(np.argmax(R))
    q=float(R[j])
    if 0<j<len(R)-1:
        a=q-R[j-1]
        b=q-R[j+1]
        if a+b>0:q+=(a-b)**2/(8*(a+b))
    return up(q,2e-9)


def group_parameters(rec,obj,Y,W,info,k,level=64,*,high_width=None):
    import warnings
    import numpy as np
    from scipy.optimize import linprog,OptimizeWarning
    from finite_bridge_condition_scan import capacity
    m=rec[4]-k+1
    l,r,Gamma=support(k,*info)
    if high_width is not None:
        Q,M,P,q=info
        assert 1<=high_width<=k
        r=high_width*P/(1-k*Q)
    if np.any(Y+float(l)*W<0) or np.any(Y+float(r)*W>1):return None
    xx=np.linspace(float(l),float(r),level+1)
    cap=capacity(Y[::4],W[::4],xx,m)
    mat=np.stack((xx,float(Gamma)-xx*xx,np.ones(level+1))).T
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',category=OptimizeWarning)
        fit=linprog([0,0,-1],A_ub=mat,b_ub=cap-1-float(Gamma),
            bounds=[(None,None),(0,None),(0,None)],method='highs-ds',options={'threads':1})
    if not fit.success or fit.x[-1]<2e-5:return None
    b,c=(F(round(float(v)*10**8),10**8) for v in fit.x[:2])
    a=1+(1+c)*Gamma
    out=[]
    start=0
    while start<level:
        lo=l+(r-l)*F(start,level)
        for last in range(level,start,-1):
            hi=l+(r-l)*F(last,level)
            beta=up(max(F(0),argmax_quad(a,b,c,lo,hi)),1e-8)
            if float(beta)+5e-6>=min(cap[start],cap[last]):continue
            A=rankcap(Y,W,lo,beta)
            B=rankcap(Y,W,hi,beta)
            if (endpoint(obj,rec[5],m,lo,beta,A) and
                    endpoint(obj,rec[5],m,hi,beta,B)):
                out.append((hi,beta,A,B))
                start=last
                break
        else:
            if level<256:return group_parameters(rec,obj,Y,W,info,k,level*2,high_width=high_width)
            return None
    return (a,b,c,tuple(out))


def candidates(rec,limit=12):
    import numpy as np
    from finite_bridge_condition_scan import calc,limit as scores
    d,n,h,H,m,z0,tool=rec
    seq=sequence(rec)
    if not seq:return
    R=seq[3]
    xs,loss,delta,p,c=scores(rec,seq)
    D=p*(1-p)+c*c
    obj=parameters(d,n,h,H,m)
    for K in range(1,min(limit,m-2)+1):
        idx=np.where(np.minimum.accumulate(K*loss-delta)>2e-6)[0]
        if not len(idx):continue
        j=int(idx[-1])
        if not j:continue
        z=F(int(xs[j]*10**9),10**9)
        Q=up(float(R)-loss[j])
        M=up(np.max((c*(1-p)/D)[:j+1]))
        P=up(np.max((c*p/D)[:j+1]))
        qmax=up(np.max((1-p)[:j+1]))
        if K*Q>F(1,2) or np.min(c[:j+1])<=0:break
        l,r,Gamma=support(K,Q,M,P,qmax)
        Y,W=calc(rec)(float(z0))
        if Y+float(r)*W>=1 or Y+float(l)*W<=0:break
        if not high_bounds(obj,z0,z,M,P,qmax):continue
        if not outer(obj,m,z0,z,R,Q,K):continue
        yield (z,R,Q,M,P,qmax,K)


def materialize(rec,row):
    import numpy as np
    from finite_bridge_condition_scan import calc
    obj=parameters(*rec[:5])
    Y,W=calc(rec)(np.linspace(1e-9,float(rec[5]),4097))
    z,R,Q,M,P,qmax,K=row
    groups=[]
    for k in range(1,K+1):
        profile=group_parameters(rec,obj,Y,W,(Q,M,P,qmax),k)
        if profile is None:return None
        groups.append(profile)
    cert=(*row[:-1],tuple(groups))
    verify(rec,cert)
    return cert


def trial_geometry(rec,joint,z,replay=None):
    X=parameters(*rec[:5])[0]
    d,n=rec[:2]
    g=Joint(d,n,X,replay=replay) if joint else Minimum(d,n,X)
    trace=[]
    mode=g.certify(z,depth=14,trace=trace)
    return mode,getattr(g,'atoms',[]),[(float(a),float(c)) for tag,a,c in trace if tag=='fail'],g.stats


def solve(rec,joint=False,cert=None,replay=None,limit=12):
    if cert is not None:
        verify(rec,cert)
        mode,atoms,fail,stats=trial_geometry(rec,joint,cert[0],replay)
        return mode,cert,atoms,fail,stats
    rows=list(candidates(rec,limit))
    if not rows:return None
    top=len(rows)-1
    bottom=-1
    result=trial_geometry(rec,joint,rows[top][0])
    if result[0]!='exchange':
        return 'gap',rows[top],result[1],result[2],result[3]
    # A monotonicity assumption is unnecessary. Only accepting boxes are saved.
    while top>bottom+1 and not joint:
        mid=(top+bottom)//2
        probe=trial_geometry(rec,joint,rows[mid][0])
        if probe[0]=='exchange':
            top=mid
            result=probe
        else:bottom=mid
    cert=materialize(rec,rows[top])
    if not cert:return None
    return result[0],cert,result[1],result[2],result[3]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    for item in sys.argv[1:]:
        d,n=map(int,item.split(','))
        file=1 if d<=100 else 2 if d<=512 else 3
        rec=next(x for x in shapes(f'finite_bridge_atomic_shapes_{file}.csv') if x[:2]==(d,n))
        rows=list(candidates(rec))
        if not rows:
            print(d,n,'no rows',flush=True)
            continue
        row=rows[-1]
        cert=materialize(rec,row)
        print(d,n,round(float(row[0]),6),row[-1],
              [len(t[-1]) for t in cert[-1]] if cert else 'rejected',
              trial_geometry(rec,False,row[0])[0],flush=True)
