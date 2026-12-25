"""Use a stratified tangent-envelope count to bound the high prototypes."""
from functools import lru_cache
from fractions import Fraction as F
from math import floor
from finite_bridge_strata import required,parameters
from finite_bridge_regression import Joint,Minimum


def lift(t,z):
    gap=(z-t)**2/(t*t*(1-2*z))
    assert 0<t<z<F(1,2) and gap<1
    return 1/(1-gap)


def fraction(t,z,y):
    return y*(y-t)*(1-2*z)/(z*(z-t)*(1-2*y)*lift(t,z))


@lru_cache(maxsize=4096)
def intervals(t,z,J):
    assert J>=1
    last=F(0)
    data=[]
    for j in range(J):
        p=F(j+1,J)
        if last>fraction(t,z,z):break
        l,r=t,z
        for _ in range(16):
            q=(l+r)/2
            if fraction(t,z,q)<=last:l=q
            else:r=q
        assert fraction(t,z,l)<=last and p>last
        data.append((l,p))
        last=p
    assert last>=fraction(t,z,z)
    slack=sum(2-p for low,p in data if p<1)
    return tuple(data),slack


@lru_cache(maxsize=4096)
def scores(d,t,z,refined=False,second=None):
    points=[t*F(i,32) for i in range(32)]
    rows=[]
    for J in (1,2,3,4,5,6,8):
        data,slack=intervals(t,z if second is None else second,J)
        if second is not None:
            assert t<second<z
            data=(*data,(second,F(1)))
        if refined:
            slack=sum(2-p-F(1,p.denominator) for low,p in data if p<1)
        for a in points:
            rate=max(p*(1-2*l)/(l-a)**2 for l,p in data)
            rows.append((rate*(1-2*a)**2,-rate*2*a*(1-a),d*rate*a*a+slack))
    # Store upward enclosures for nonnegative values Z, T.
    unit=1<<40
    return tuple(tuple(-((-p*unit)//1) for p in row) for row in rows)


def count(d,t,z,lo,Z,refined=False,second=None):
    assert min(lo,Z)>=0
    unit=1<<40
    a=int(-((-Z*unit)//1))
    c=int((lo*unit)//1)
    best=min(A*a+B*c+C*unit for A,B,C in scores(d,t,z,refined,second))
    return min(d,max(0,best//(unit*unit)))


@lru_cache(maxsize=8192)
def upper(d,M,N):
    assert 0<=N<=d and 2<=M<=d
    if N==0:return 0
    if N==d:return M
    return min(N,M-required(d,M,d-N))


def protected(Parent):
    class Guard(Parent):
        def setup(self,M,t,z,K,refined=False,second=None,subcap=None):
            self.M,self.t,self.z,self.K=M,t,z,K
            self.refined=refined
            self.second=second
            self.subcap=subcap
            self._used=[]
            assert 0<t<z<F(1,2)
            assert self.n<M<self.d and 0<K<M
            self.dispersion_info=lru_cache(maxsize=2048)(self.dispersion_info)

        def cover(self,a,c,z,u):
            hit=self.total_cover(a,c,z,u)
            if self.subcap is None or hit not in ('single','packed'):return hit
            from finite_bridge_second_count import sufficient
            if sufficient(self,a,c,z,u):return hit

        def total_cover(self,a,c,z,u):
            if not (a>=2 and self.t<=z<=u<=self.z):return None
            if self.refined=='clipped':
                from finite_bridge_count_clipped import sufficient as clipped
                if clipped(self,a,c):return 'clipped'
            info=self.dispersion_info(a,c,z,u)
            if info is None:return None
            if not info:return 'water'
            l,r,var,Z=info
            N=count(self.d,self.t,self.z,l,Z,self.refined,self.second)
            if self.refined in ('outlier','packed','clipped','water','waterpacked'):
                residual=Z-z*z/(1-2*z)
                if residual<0:return 'largest'
                cap=count(self.d-1,self.t,self.z,max(F(0),l-u),
                          residual,self.refined,self.second)
                N=min(N,1+cap)
            k=upper(self.d,self.M,N)
            self._used.append((a,c,z,u,l,Z,N,k))
            if k<=self.K:return 'single'
            if self.refined in ('packed','clipped','waterpacked') and self.second is not None:
                from finite_bridge_count_dp import sufficient
                if sufficient(self.d,self.M,self.K,self.t,self.second,l,u,Z,z):return 'packed'

        def spread(self,a,c,z,u):
            if z<self.z<u:
                if self.cover(a,c,z,self.z):
                    return super().spread(a,c,self.z,u)
            if u<=self.z and (hit:=self.cover(a,c,z,u)):return hit
            return super().spread(a,c,z,u)

        def exchange(self,a,c,z):
            if self.cover(a,c,z,self.z):return super().exchange(a,c,self.z)
            return super().exchange(a,c,z)
    return Guard


def geometry(rec,M,z,K,joint=False,replay=None,depth=14,refined=False,second=None,subcap=None):
    d,n,h,H,m,t,tool=rec
    X=parameters(*rec[:5])[0]
    base=Joint
    if refined in ('water','waterpacked'):
        from finite_bridge_water_clipped import Guard as base
        assert joint
    g=protected(base)(d,n,X,replay=replay) if joint else protected(Minimum)(d,n,X)
    if subcap is not None:assert refined=='waterpacked' and second is not None
    g.setup(M,t,z,K,refined,second,subcap)
    trace=[]
    mode=g.certify(t,depth=depth,trace=trace)
    failed=[(float(a),float(c)) for h,a,c in trace if h=='fail']
    nearby=[v for v in g._used if float(v[0])==failed[0][0]] if failed else []
    used=[v[-1] for v in g._used if v[-1]<=K]
    return mode,getattr(g,'atoms',[]),failed,max(used,default=0),[r[-1] for r in nearby[:3]]


if __name__=='__main__':
    import sys
    from finite_bridge_pad_scan import source
    for item in sys.argv[1:]:
        d,n,z,add,K=item.split(',')
        rec=source(int(d),int(n))
        mode,atoms,fail,used,why=geometry(rec,int(n)+int(add),F(z),int(K),False)
        print(d,n,z,add,K,mode,fail,used,why,flush=True)
