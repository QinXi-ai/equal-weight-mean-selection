"""Condition once on an exceptional tail position before rank-one sampling."""
from fractions import Fraction as F
from functools import lru_cache
import sys
from finite_bridge_sequence import (parameters,inner,gram,shapes,low,high,I,
    mul,proves,plus,times,Joint,Minimum,sparse,propose as sequence)
from finite_bridge_twin import UNIT,fraction


def sharp(H,N,C2G2,v,l,r):
    if not v>=F(1,2):return False
    lo=plus(times(v,H),N)
    hi=plus(times(1-v,H),times(-1,N))
    return proves(plus(times(4,mul(lo,hi)),times(-1,C2G2)),l,r,24)


def range_x(obj,a,b):
    _,g,ss,y,dy,w,dw=obj
    G,U,P,C,N,H=gram(g,y,dy,w,dw)
    p=mul(U,P)
    q=plus(G,times(-1,p))
    c=mul(U,C)
    l=low(2*a/(1-g)-1)
    r=high(2*b/(1-g)-1)
    return (fraction(c,q,l,r),fraction(times(-1,C),P,l,r))


def demand(obj,a,b,B0,B1):
    _,g,ss,y,dy,w,dw=obj
    G,U,P,C,N,H=gram(g,y,dy,w,dw)
    p=mul(U,P)
    q=plus(G,times(-1,p))
    c=mul(U,C)
    gain=plus(times(B0-1,q),times(B1-1,p))
    test=plus(mul(p,q,gain),times(-1,mul(c,c,G)))
    return proves(test,low(2*a/(1-g)-1),high(2*b/(1-g)-1),18)


def endpoint(obj,cut,m,x,beta,R):
    _,g,ss,y,dy,w,dw=obj
    G,U,P,C,N,H=gram(g,y,dy,w,dw)
    P=plus(P,times(x,C))
    l=I(-1)
    r=high(2*cut/(1-g)-1)
    if not (beta>0 and R>0):return False
    alpha=I(beta).sqrt()
    for sign in (-1,1):
        A=plus(P,times(sign*alpha,C))
        if not (proves(A,l,r) and proves(plus(G,times(-1,mul(U,A))),l,r)):return False
    N=times(beta,N)
    H=plus(mul(P,plus(G,times(-1,mul(U,P)))),N)
    return (proves(plus(H,[I(-F(1,1<<45))]),l,r) and
            proves(plus(times(R,H),times(-1,N)),l,r,24) and
            sharp(H,N,times(beta,mul(C,C,G,G)),max(F(1,2),(m-2)*R),l,r))


def outer(obj,m,cut,z,R,Q,count=1):
    _,g,ss,y,dy,w,dw=obj
    G,U,P,C,N,H=gram(g,y,dy,w,dw)
    l=I(-1)
    t=low(2*cut/(1-g)-1)
    r=high(2*z/(1-g)-1)
    if not (0<cut<z<F(1,2) and 0<Q<R):return False
    for sign in (-1,1):
        A=plus(P,times(sign,C))
        if not (proves(A,l,r) and proves(plus(G,times(-1,mul(U,A))),l,r)):return False
    return (proves(plus(H,[I(-F(1,1<<45))]),l,r) and
            proves(plus(times(R,H),times(-1,N)),l,r,24) and
            proves(plus(times(Q,H),times(-1,N)),t,r,24) and
            sharp(H,N,mul(C,C,G,G),(m-1-count)*R+count*Q,l,r))


@lru_cache(maxsize=1024)
def verify(rec,cert):
    d,n,h,H,m,z0,tool=rec
    assert h<m<=min(n,d-1) and inner(*rec)
    obj=parameters(d,n,h,H,m)
    z,R,Q,parts=cert
    assert sparse(H,*obj[2],z,refresh=True) and outer(obj,m,z0,z,R,Q)
    a=z0
    for b,B0,B1,endpoints in parts:
        assert a<b<=z and len(endpoints)==4 and min(B0,B1)>0
        assert demand(obj,a,b,B0,B1)
        intervals=range_x(obj,a,b)
        for j,(xrange,beta) in enumerate(zip(intervals,(B0,B1))):
            assert xrange is not None
            assert xrange>=endpoints[2*j][0] and xrange<=endpoints[2*j+1][0]
            for x,cap in endpoints[2*j:2*j+2]:
                assert endpoint(obj,z0,m,x,beta,cap)
        a=b
    assert a==z
    return obj[0]


def pick_parts(rec,obj,a,b,Y,W,depth):
    import numpy as np
    from finite_bridge_condition_scan import capacity
    intervals=range_x(obj,a,b)
    if None not in intervals:
        xs=[]
        scale=10**9
        for iv in intervals:
            xs.extend((F((iv.lo*scale)//UNIT-1,scale),F(-((-iv.hi*scale)//UNIT)+1,scale)))
        limits=capacity(Y,W,np.array(list(map(float,xs))),rec[4])
        for eps in (3e-6,2e-5,.0001):
            B0=F(int((min(limits[:2])-eps)*scale),scale)
            B1=F(int((min(limits[2:])-eps)*scale),scale)
            if min(B0,B1)<=0 or not demand(obj,a,b,B0,B1):break
            endpoints=[]
            for x,beta in zip(xs,(B0,B0,B1,B1)):
                P=Y+float(x)*W
                R=float(beta)*W**2/(P*(1-P)+float(beta)*W**2)
                index=int(np.argmax(R))
                q=float(R[index])
                if 0<index<len(R)-1:
                    left=q-R[index-1]
                    right=q-R[index+1]
                    if left+right>0:q+=(left-right)**2/(8*(left+right))
                lim=F(int((q+1e-9)*10**11)+1,10**11)
                if not endpoint(obj,rec[5],rec[4],x,beta,lim):break
                endpoints.append((x,lim))
            if len(endpoints)==4:return [(b,B0,B1,tuple(endpoints))]
    if not depth:return None
    mid=(a+b)/2
    left=pick_parts(rec,obj,a,mid,Y,W,depth-1)
    if not left:return None
    right=pick_parts(rec,obj,mid,b,Y,W,depth-1)
    return left+right if right else None


def propose(rec):
    import numpy as np
    from finite_bridge_condition_scan import calc,limit
    d,n,h,H,m,z0,tool=rec
    seq=sequence(rec)
    if not seq:return None
    R=seq[3]
    xs,loss,delta,p,c=limit(rec,seq)
    good=np.minimum.accumulate(loss-delta)>5e-7
    if not good[0]:return None
    last=int(np.where(good)[0][-1])
    obj=parameters(d,n,h,H,m)
    Y,W=calc(rec)(np.linspace(1e-9,float(z0),4097))
    for factor in (1.,.97,.85):
        j=int(last*factor)
        z=F(int(xs[j]*10**9),10**9)
        Q=F(int((float(R)-loss[j]+5e-9)*10**11)+1,10**11)
        if not outer(obj,m,z0,z,R,Q):continue
        parts=pick_parts(rec,obj,z0,z,Y,W,5)
        if parts:
            cert=(z,R,Q,tuple(parts))
            verify(rec,cert)
            return cert
    return None


def solve(rec,joint=False,cert=None,replay=None):
    if cert is None:cert=propose(rec)
    if not cert:return None
    X=verify(rec,cert)
    d,n=rec[:2]
    g=Joint(d,n,X,replay=replay) if joint else Minimum(d,n,X)
    trace=[]
    result=g.certify(cert[0],depth=14,trace=trace)
    return result,cert,getattr(g,'atoms',[]),[(float(a),float(c)) for tag,a,c in trace if tag=='fail'],g.stats


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    for item in sys.argv[1:]:
        d,n=map(int,item.split(','))
        file=1 if d<=100 else 2 if d<=512 else 3
        rec=next(x for x in shapes(f'finite_bridge_atomic_shapes_{file}.csv') if x[:2]==(d,n))
        trial=solve(rec)
        if trial:
            result,cert,atoms,fail,stats=trial
            print(d,n,result,round(float(cert[0]),6),len(cert[-1]),fail,dict(stats),flush=True)
        else:print(d,n,'proposal failed',flush=True)
