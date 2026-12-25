"""Reweight two-moment candidate subsets after seeing the target vector."""
import sys
from functools import lru_cache
from fractions import Fraction as F
from finite_bridge_strata import (parameters,gram,check_spectrum,required,proof,
        float_hint,inner,shapes,low,high,I,mul,proves,plus,times)
from finite_bridge_joint import Guard as Joint
from universal_geom_min_guard import Guard as Minimum


def ceiling(d,m,L):
    # Smallest integer group that forces at least L selected positions.
    k=((d-1)*L+m-1)//m+1
    if k>m:k=((d-1)*L+m-2)//(m-1)
    assert 1<k<=d and required(d,m,k)>=L>required(d,m,k-1)
    mu=F(m*k,d)
    v=mu*(1-F(k,d))*F(d-m,d-1)
    assert v<=(mu-L)*(min(k,m)-mu)
    return k


def caps(d,m,z,thresholds):
    start=1
    prev=z
    prev_lo=F(0)
    out=[]
    for L,lo,s in thresholds:
        assert 2<=L<m and prev_lo<=lo<s<prev
        k=ceiling(d,m,L)
        assert k>start
        out.append((k-start,prev_lo,prev))
        start=k
        prev=s
        prev_lo=lo
    out.append((d+1-start,prev_lo,prev))
    assert sum(num for num,lo,v in out)==d
    return tuple(out)


@lru_cache(maxsize=1024)
def verify_profile(rec,profile):
    d,n,h,H,m,z0,tool=rec
    z,R,C0,conditions=profile
    assert conditions and z0<z<F(1,2)
    L,_,s=conditions[0]
    delta=(m-1)*R-C0
    assert delta>0
    RH=R-delta/(L-1)
    source=(*rec,z,s,ceiling(d,m,L),R,RH,C0)
    assert proof(source) is not None
    X,g,ss,y,dy,w,dw=parameters(d,n,h,H,m)
    G,U,A,C,N,B=gram(g,y,dy,w,dw)
    for L,lo,s in conditions:
        RH=R-delta/(L-1)
        assert RH>0 and proves(plus(times(RH,B),times(-1,N)),
                               low(2*s/(1-g)-1),high(2*z/(1-g)-1),18)
        if lo:
            assert proves(plus(times(RH,B),times(-1,N)),I(-1),
                          high(2*lo/(1-g)-1),18)
    return caps(d,m,z,conditions)


def suggest(rec,entry):
    import numpy as np
    d,n,h,H,m,z0,tool,z,s,k,R,RH,C0=entry
    delta=(m-1)*R-C0
    if delta<=0:return None
    X,g,ss,y,dy,w,dw=parameters(d,n,h,H,m)
    if proof(entry) is None:return None
    G,U,A,C,N,B=gram(g,y,dy,w,dw)
    g1,yy,dyy,ww,dww=map(float,(g,y,dy,w,dw))
    x0=(1-g1)/2
    xs=np.r_[np.linspace(0,x0,2049)[:-1],np.linspace(x0,float(z),2049)]
    u=xs/x0-1
    a=g1*yy+u*(g1*dyy-yy)
    c=g1*ww+u*(g1*dww-ww)
    spec=(1+u)*c*c/(a*(1-2*xs-(1+u)*a)+(1+u)*c*c)
    suffix=np.maximum.accumulate(spec[::-1])[::-1]
    prefix=np.maximum.accumulate(spec)
    thresholds=[]
    r=high(2*z/(1-g)-1)
    # Keep all the small counts and a geometric progression of large counts.
    pool={2,3,4,5,6,required(d,m,k),m-1}
    pool.update(int(round(float(v))) for v in np.geomspace(6,m-1,11))
    for L in sorted(pool):
        if not 2<=L<m:continue
        RH=R-delta/(L-1)
        idx=np.where(suffix[2048:]<float(RH)-1e-10)[0]
        if not len(idx):continue
        first=2048+int(idx[0])
        if first>=len(xs)-1:continue
        s=F(int(xs[first]*10**9)+1,10**9)
        if s>=z or (thresholds and s>=thresholds[-1][2]):continue
        if proves(plus(times(RH,B),times(-1,N)),low(2*s/(1-g)-1),r,18):
            lo=thresholds[-1][1] if thresholds else F(0)
            ind=np.where(prefix[:2048]<float(RH)-1e-10)[0]
            if len(ind):
                lowcut=F(int(xs[int(ind[-1])]*10**9),10**9)
                if lowcut>lo and proves(plus(times(RH,B),times(-1,N)),I(-1),
                                        high(2*lowcut/(1-g)-1),18):
                    lo=lowcut
            thresholds.append((L,lo,s))
    if not thresholds:return None
    return (z,R,C0,tuple(thresholds))


@lru_cache(maxsize=1024)
def total_bound(table):
    return sum(n*p for n,l,p in table)


@lru_cache(maxsize=1024)
def minimum_bound(table):
    return sum(n*l for n,l,p in table)


@lru_cache(maxsize=4096)
def square_bound(table,lo,hi,u):
    """Bound sum F from both sides and the unweighted second moment above."""
    table=tuple((j,l,min(s,u)) for j,l,s in table)
    hi=min(hi,total_bound(table))
    lo=max(lo,minimum_bound(table))
    if hi<lo:return None
    left=hi-minimum_bound(table)
    Z=V=F(0)
    # After sorting in decreasing order, the lower bounds are reversed.
    index=len(table)-1
    remaining=table[index][0]
    for j,_,p in table:
      while j>0:
        count=min(j,remaining)
        lowcut=table[index][1]
        if lowcut>p:return None
        full=min(count,left//(p-lowcut)) if p>lowcut else count
        left-=full*(p-lowcut)
        Z+=full*p*p/(1-2*p)
        V+=full*p*p
        if full<count:
            mid=lowcut+left
            Z+=mid*mid/(1-2*mid)+(count-full-1)*lowcut**2/(1-2*lowcut)
            V+=mid*mid+(count-full-1)*lowcut**2
            left=F(0)
        j-=count
        remaining-=count
        if remaining==0:
            index-=1
            if index>=0:remaining=table[index][0]
    assert left==0
    left=lo
    m=sum(j for j,l,p in table)
    floor=F(0)
    for j,l,p in reversed(table):
        if left<=p*m:
            floor+=left**2/(m-2*left)
            break
        floor+=j*p*p/(1-2*p)
        left-=j*p
        m-=j
    return lo,hi,floor,Z,V


def stratified(base):
    class Guard(base):
        def bind(self,rec,offers=(),cert=None,limit=10):
            self.rec=rec
            self.z0=rec[5]
            self.used={}
            self.known={}
            self.offers=offers
            self.cert=cert
            if cert is None:
                keys=sorted(offers)
                if len(keys)>limit:
                    keys=[keys[round((len(keys)-1)*i/(limit-1))] for i in range(limit)]
                self.keys=keys
            else:
                self.keys=sorted(cert)
                for z in self.keys:
                    self.known[z]=verify_profile(rec,cert[z])
                    self.used[z]=cert[z]

        def get_table(self,z):
            if z not in self.known:
                candidate=suggest(self.rec,self.offers[z])
                self.known[z]=None if candidate is None else caps(
                    self.d,self.rec[4],z,candidate[-1])
                if candidate is not None:self.used[z]=candidate
            return self.known[z]

        def exchange(self,a,c,z):
            # For large A the original cutoff is sufficient. At low A
            # only the part of the rectangle not covered by the largest
            # valid profile is sent to the geometry checks.
            if c>=self.n-self.d*self.z0 and not self.keys:
                return super().exchange(a,c,z)
            cut=z
            for t in reversed(self.keys):
                table=self.get_table(t)
                if table is not None and (total_bound(table)<self.n-c or minimum_bound(table)>self.n-a):
                    cut=t
                    break
            return super().exchange(a,c,cut)

        def dispersion_info(self,a,c,z,u):
            info=super().dispersion_info(a,c,z,u)
            if not info:return info
            lo,hi,var,Z=info
            for cap in self.keys:
                if cap<u:continue
                table=self.get_table(cap)
                if table is None:continue
                data=square_bound(table,lo,hi,u)
                if data is None:return ()
                lo,hi,floor,ceiling,second=data
                if floor>Z:return ()
                Z=min(Z,ceiling)
                var=min(var,second-lo*lo/self.d,
                        (Z-lo*lo/(self.d-2*lo))*(1-2*lo/self.d)**2)
                if var<0:return ()
                break
            return lo,hi,var,Z
    return Guard


def try_cell(rec,joint=True,cert=None,replay=None,limit=10,depth=14):
    d,n,h,H,m,z0,tool=rec
    assert h<m<=min(d-1,n) and inner(*rec)
    X=parameters(d,n,h,H,m)[0]
    offers={} if cert is not None else {entry[7]:entry for _,entry in float_hint(*rec)}
    if cert is None and not offers:return None
    g=stratified(Joint if joint else Minimum)(d,n,X,**({'replay':replay} if joint else {}))
    g.bind(rec,offers,cert,limit)
    trace=[]
    result=g.certify(z0,depth=depth,trace=trace)
    return result,g.used,getattr(g,'atoms',[]),[(float(a),float(c)) for tag,a,c in trace if tag=='fail'],g.stats


if __name__=='__main__':
    for row in sys.argv[1:]:
        d,n=map(int,row.split(','))
        file=1 if d<=100 else 2 if d<=512 else 3
        rec=next((r for r in shapes(f'finite_bridge_atomic_shapes_{file}.csv') if r[:2]==(d,n)),None)
        if rec:
            for joint in (False,True):
                y=try_cell(rec,joint)
                if not y:break
                mode,profiles,atoms,fail,stats=y
                print(d,n,joint,mode,len(atoms),fail,dict(stats),
                      [(round(float(z),4),round(n-float(total_bound(caps(d,rec[4],z,p[-1]))),3))
                       for z,p in profiles.items()] if not joint else '',flush=True)
                if mode=='exchange':break
