"""Recursive worst ranks for arbitrary nonincreasing scores.

At every stage an initial group receives at least one candidate. Sample the
remaining population recursively at the largest possible residual size, then
thin uniformly to the actual residual size. Earlier weights dominate every
removed weight, and one extra initial candidate is still available.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
import sys
from finite_bridge_strata_guard import (parameters,gram,inner,shapes,low,high,I,
    mul,proves,plus,times,Joint,Minimum)
from finite_bridge_strata import sparse
from universal_geom_guard import sqrt_up


@lru_cache(maxsize=4096)
def ranks(d,m):
    assert 1<=m<=d
    out=[]
    used=0
    while m>1 and m<d:
        k=max(1+(d+m-2)//m,(d+m-3)//(m-1))
        b=min(m,k)
        assert 1<k<=d-m+1
        mu=F(m*k,d)
        v=mu*(1-F(k,d))*F(d-m,d-1)
        assert v<=(mu-1)*(b-mu)
        used+=k
        out.append(used)
        d-=k
        m-=1
    if m==1:out.append(used+d)
    else:out.extend(range(used+1,used+d+1))
    return tuple(out)


def geometry_constants(d,m):
    indices=ranks(d,m)
    assert indices[-1]==d and len(indices)==m
    gaps=[b-a for a,b in zip(indices,indices[1:]+(d+1,))]
    initial=indices[0]-1
    second=indices[1]-1
    return (initial,second,sum(g*g for g in gaps),
            sum(g*g for g in gaps[1:]),max(gaps),max(gaps[1:]))


@lru_cache(maxsize=512)
def verify(rec,certificate):
    d,n,h,H,m,z0,tool=rec
    assert h<m<=min(d-1,n) and inner(*rec)
    t,A,B,R,Cmid,levels=certificate
    assert levels and 0<t<z0 and min(A,B,R)>0 and Cmid>=F(1,2)
    z=levels[-1][0]
    assert z0<z<F(1,2)
    X,g,ss,y,dy,w,dw=parameters(d,n,h,H,m)
    assert sparse(H,*ss,z,refresh=True)
    G,U,P,C,N,Q=gram(g,y,dy,w,dw)
    l=I(-1)
    r=high(2*z/(1-g)-1)
    o0=low(2*z0/(1-g)-1)
    o1=high(2*z0/(1-g)-1)
    assert proves(plus(Q,[I(-F(1,1<<45))]),l,r)
    for sign in (-1,1):
        a=plus(P,times(sign,C))
        assert proves(a,l,r)
        assert proves(plus(G,times(-1,mul(U,a))),l,r)
    # R(x) <= R - A(t-x)^2 on the lower part, and analogously above.
    xx=plus(times((1-g)/2,U),[I(-t)])
    D=plus(times(R,Q),times(-1,N))
    w2=mul(xx,xx,Q)
    assert proves(plus(D,times(-A,w2)),l,high(2*t/(1-g)-1),24)
    assert proves(plus(D,times(-B,w2)),low(2*t/(1-g)-1),r,24)
    # An outer coordinate pays for the worst inner deficiency.
    loss=(m-1)*R-Cmid
    assert proves(plus(D,times(-loss,Q)),o0,r,20)
    def margin(c,a,b):
        lo=plus(times(c,Q),N)
        hi=plus(times(1-c,Q),times(-1,N))
        return proves(plus(times(4,mul(lo,hi)),times(-1,mul(C,C,G,G))),a,b,24)
    assert margin(Cmid,l,o1)
    prev=z0
    for u,c in levels:
        assert c>=F(1,2) and prev<u<=z and margin(c,o0,high(2*u/(1-g)-1)),(d,n,float(c),float(u))
        prev=u
    return X


def propose(rec,limit=22):
    import numpy as np
    d,n,h,H,m,z0,tool=rec
    X,g,ss,y,dy,w,dw=parameters(d,n,h,H,m)
    assert inner(*rec)
    start=float(z0)
    g,y,dy,w,dw=map(float,(g,y,dy,w,dw))
    x0=(1-g)/2
    def eval_all(x):
        u=x/x0-1
        a=g*y+u*(g*dy-y)
        c=g*w+u*(g*dw-w)
        Q=a*(1-2*x-(1+u)*a)+(1+u)*c*c
        R=(1+u)*c*c/np.maximum(1e-10,Q)
        r=c*(1-2*x)/np.maximum(1e-10,Q)
        margin=(1+np.sqrt(np.maximum(0,1-r*r)))/2-R
        ok=(a>np.abs(c))&((1+u)*(a+np.abs(c))<1-2*x)&(Q>0)&(np.abs(r)<1)
        return R,margin,ok
    xs=np.linspace(0,start,16385)
    R0,margin,ok=eval_all(xs)
    ix=int(np.argmax(R0))
    if not 0<ix<len(xs)-1 or not np.all(ok):return None
    step=(R0[ix+1]-R0[ix-1])/(2*(2*R0[ix]-R0[ix-1]-R0[ix+1]))
    t=F(round((ix+step)*start/(len(xs)-1)*10**10),10**10)
    scale=10**11
    R=F(ceil((eval_all(float(t))[0]+2e-10)*scale),scale)
    Cmid=F(int((margin.min()-1e-8)*scale),scale)
    if Cmid<F(1,2):return None
    grid=np.linspace(start,min(.45,start+.1),8193)
    R1,M1,ok1=eval_all(grid)
    stop=np.flatnonzero((~ok1)|(R1>float(Cmid-(m-2)*R)-1e-8)|(M1<.5000001))
    last=int(stop[0])-1 if len(stop) else len(grid)-1
    if last<2:return None
    def good(j):
        z=F(int(grid[j]*10**9),10**9)
        return sparse(H,*ss,z,refresh=True)
    if not good(last):
        lo=0
        while last-lo>1:
            mid=(lo+last)//2
            if good(mid):lo=mid
            else:last=mid
        last=lo
    if last<2:return None
    grid=grid[:last+1]
    R1=R1[:last+1]
    M1=np.minimum.accumulate(M1[:last+1])
    def slope(x,y):
        q=np.min((float(R)-y)/np.maximum((x-float(t))**2,1e-20))
        return F(int(.998*q*10**9),10**9)
    A=slope(xs[:ix+1],R0[:ix+1])
    B=min(slope(xs[ix:],R0[ix:]),slope(grid,R1))
    if min(A,B)<=0:return None
    delta=float((m-1)*R)-M1+1e-8
    # Sample the transition where the required deficiency leaves zero.
    keys={last}
    free=np.flatnonzero(delta<=0)
    if len(free):keys.add(int(free[-1]))
    first=int(free[-1])+1 if len(free) else 1
    if first<=last:
        keys.update(round(v) for v in np.linspace(first,last,limit//2))
        keys.update(int(np.searchsorted(delta,v)) for v in
                    np.geomspace(max(1e-8,delta[first]),max(1e-8,delta[-1]),limit//2))
    levels=tuple((F(int(grid[j]*10**9),10**9),F(int((M1[j]-1e-8)*scale),scale))
                 for j in sorted(keys) if 0<j<=last)
    obj=t,A,B,R,Cmid,levels
    verify(rec,obj)
    return obj


def bounds(d,m,certificate,z,u,c):
    t,A,B,R,Cmid,_=certificate
    delta=(m-1)*R-c
    if delta<=0:return None
    i,j,sa,sb,ma,mb=geometry_constants(d,m)
    lo=(d-i)*t-sqrt_up(sa*delta/A)+max(F(0),z-t)
    hi=j*u+(d-j)*t+sqrt_up(sb*delta/B)
    return lo,hi


def recursive(base):
    class Guard(base):
        def set_profile(self,rec,certificate):
            self.rec=rec
            self.seq=certificate
            self.m=rec[4]
            self.cuts=[]
            for u,c in self.seq[-1]:
                self.cuts.append((u,c,bounds(self.d,self.m,self.seq,rec[5],u,c)))

        def exchange(self,a,c,z):
            cut=z
            for u,_,pair in reversed(self.cuts):
                if pair is None or pair[0]>self.n-a or pair[1]<self.n-c:
                    cut=u
                    break
            return super().exchange(a,c,cut)

        def dispersion_info(self,a,c,z,u):
            info=super().dispersion_info(a,c,z,u)
            if not info:return info
            d,m=self.d,self.m
            t,A,B,R,Cmid,_=self.seq
            for cap,p,_ in self.cuts:
                if cap<u:continue
                cut=bounds(d,m,self.seq,z,u,p)
                if not cut:return ()
                lo,hi,var,Z=info
                lo=max(lo,cut[0])
                hi=min(hi,cut[1])
                if lo>hi:return ()
                i,j,sa,sb,ma,mb=geometry_constants(d,m)
                delta=(m-1)*R-p
                lower_delta=ma*delta/A
                upper_delta=j*(u-t)**2+mb*delta/B
                diff=max(lo-d*t,d*t-hi,F(0))
                var=min(var,i*t*t+lower_delta+upper_delta-diff**2/d)
                remainder=i*t*t+lower_delta/(1-2*t)+upper_delta/(1-2*u)
                Z=min(Z,d*t*t/(1-2*t)+(2*t*(1-t)*(hi-d*t)+remainder)/(1-2*t)**2)
                var=min(var,(Z-lo*lo/(d-2*lo))*(1-2*lo/d)**2)
                if var<0:return ()
                return lo,hi,var,Z
            return info
    return Guard


def solve(rec,joint=False,cert=None,replay=None,limit=22):
    if cert is None:cert=propose(rec,limit)
    if not cert:return None
    X=verify(rec,cert)
    d,n,h,H,m,z0,tool=rec
    g=recursive(Joint if joint else Minimum)(d,n,X,**({'replay':replay} if joint else {}))
    g.set_profile(rec,cert)
    trace=[]
    result=g.certify(z0,depth=14,trace=trace)
    return result,cert,getattr(g,'atoms',[]),[(float(a),float(c)) for tag,a,c in trace if tag=='fail'],g.stats


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    for item in sys.argv[1:]:
        d,n=map(int,item.split(','))
        file=1 if d<=100 else 2 if d<=512 else 3
        rec=next((x for x in shapes(f'finite_bridge_atomic_shapes_{file}.csv') if x[:2]==(d,n)),None)
        if rec:
            cert=propose(rec)
            if not cert:
                print(d,n,'no sequence',flush=True)
                continue
            result,_,atoms,fail,stats=solve(rec,False,cert)
            print(d,n,result,fail,dict(stats),[round(float(v),6) for v in cert[:-1]],flush=True)
            print([(round(float(z),5),None if box is None else
                    tuple(round(float(x),3) for x in box))
                   for z,c in cert[-1][::3] for box in [bounds(d,rec[4],cert,rec[5],z,c)]],flush=True)
