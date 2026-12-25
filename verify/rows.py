"""Single-anchor reduction for every budget in a row. Exact rational checks."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets
from math import isqrt
from collections import Counter
from functools import lru_cache
import gzip,json
from pathlib import Path
from certificate import path,exact_pair
from verify_tail94 import node,hull
from verify_lift94 import partitions
from universal import sums_exact
from preceding import root_bounds
def lim_bounds(d,j,places=12):
    p=j+1;D=d-2*j-1
    den=10**places
    w=p*D*(d-p)*den**2
    z=isqrt(w)
    hi=F(p*(d-p)*den-z,d*j*den)
    return hi-F(int(z*z!=w),d*j*den),hi
def kap(d,j,b):
    D=d-2*j-1
    delta=F(j*(j+1),d*D)
    return (b*j/D-delta)**2/delta
def slope(d,j,b):
    return F(2*j,d-2*j-1)*(b*d/(j+1)-1)
def wval(d,j,b):
    return 2*b-1-kap(d,j,b)
def interval(d,j,start,stop=0,places=6):
    lo=(lim_bounds(d,j)[0] if not stop else root_bounds(d,stop,j)[0])
    hi=root_bounds(d,start,j)[1]
    q=10**places
    return F(int(lo*q),q),F(-int(-hi*q//1),q)
def knots(d,j,start,stop,r):
    lo,hi=interval(d,j,start,stop)
    return tuple(lo+(hi-lo)*i/r for i in range(r+1))
def poly(d,j,bs):
    out=[(bs[0],kap(d,j,bs[0])),(bs[-1],kap(d,j,bs[-1]))]
    for a,c in zip(bs,bs[1:]):
        out.append(((a+c)/2,kap(d,j,a)+slope(d,j,a)*(c-a)/2))
    return tuple(sorted(set(out)))

def central(d,j,bs):
    l=F(j*(d-j),d*(d-1))/bs[0]
    h=F((j+1)*(d-j-1),d*(d-1))/bs[-1]
    return F(int(10000*l)+1,10000),F(int(10000*h),10000)
def fit(d,j,start,stop,cap,grid,r,*,inner=None,name=None):
    bs=knots(d,j,start,stop,r)
    if inner is None:inner=central(d,j,bs)
    g=(F(0),)+tuple(grid)+(cap,)
    if name is None:name=f'row{d}_n{start}_to_{stop or "inf"}'
    return name,d,j,start,stop,bs,g,inner

def profiles(d,g,inner):
    # A single positive node of the truncated hull plus d-1 nodes of the full hull.
    l,h=inner
    nodes=hull(g)[1:]
    ends=set(hull([t for t in g if t<l]+[l])[1:]+hull([h]+[t for t in g if t>h]))
    assert nodes[0][0]==nodes[0][1] and any(x==z for x,z in ends)
    for prof in multisets(nodes,d):
        if any(x in ends for x in prof):yield prof
    for u in sorted(ends-set(nodes)):
        for v in multisets(nodes,d-1):
            yield tuple(sorted((u,)+v))

@lru_cache(128)
def matrix(k,n):
    count=sum(k)
    atoms=tuple(a[:-1] for a in sums_exact(k+(n,),n))
    rows=[[1]*len(atoms)]
    for i,h in enumerate(k):rows.append([a[i] for a in atoms])
    for i,h in enumerate(k):
        for j in range(i,len(k)):
            if i!=j or h>1:rows.append([a[i]*(a[j]-(i==j)) for a in atoms])
    return tuple(map(tuple,rows))
def forms(prof,n):
    c=Counter(prof)
    k=tuple(c.values());v=list(c)
    A=matrix(k,min(n,sum(k)))
    s=[F(0)];z=[F(0)]
    for (t,f),h in c.items():
        s.append(h*t)
        z.append(h*(f-t)/2)
    for i,h in enumerate(k):
        x,u=v[i]
        for j in range(i,len(k)):
            if i==j and h==1:continue
            y,w=v[j]
            s.append(F(0));z.append(h*(k[j]-(i==j))*(x*w+y*u)/2)
    assert len(s)==len(A)==len(z)
    return A,s,z
def rhs(s,z,b,k):
    return [F(1)]+[b*t+k*f for t,f in zip(s[1:],z[1:])]

def systems(d,j,start,bs,g,inner):
    P=poly(d,j,bs)
    if len(inner)==4:
        from two_centers import profiles_two
        it=profiles_two(d,g,inner)
    else:it=profiles(d,g,inner)
    for prof in it:
        A,s,z=forms(prof,start)
        for b,k in P:
            yield prof,b,k,A,rhs(s,z,b,k)

# Segment key (dimension, first n) -> (last n, active j, cap in 1/10000,
# number of beta intervals, grid denominator, grid numerators).
TABLE={
 (8,9):(0,1,4683,1,1000,[308,341]),
 (9,9):(0,1,4629,1,1000,[277,289,343]),
 (10,10):(12,2,4584,1,1000,[248,261,337,350]),
 (10,13):(0,1,4584,1,1000,[251,265,333,349]),
 (11,11):(0,2,4546,3,1000,[243,260,319,327,345]),
 (12,11):(0,2,4479,3,1000,[258,299,304,318]),
 (13,12):(0,2,4421,3,1000,[245,282,297]),
 (14,13):(0,2,4370,2,1000,[238,267,271,301]),
 (15,14):(0,2,4326,2,1000,[239,254,257,296]),
 (16,15):(0,2,4295,3,10000,[2326,2450,2955]),
 (17,15):(20,3,4270,5,10000,[2085,2271,2781,2892]),
 (17,21):(0,2,4270,2,100000,[22235,23501,28200,29244]),
 (19,17):(22,3,4185,1,10000,[2232,2566,2673]),
 (19,23):(34,3,4185,1,10000,[2207,2589,2691]),
 (19,35):(55,3,4185,1,1000,[220,261,271]),
 (19,56):(100,3,4185,1,1000,[201,261,271]),
 (19,101):(0,3,4185,1,10000,[2070,2637,2732]),
 (20,18):(36,3,4160,2,10000,[2237,2467,2620]),
 (20,37):(0,3,4160,2,1000,[218,251,261]),
 (21,19):(38,3,4130,2,1000,[222,238,261]),
 (21,39):(0,3,4130,4,1000,[221,242,254]),
 (22,20):(40,3,4110,2,1000,[218,229,259]),
 (22,41):(0,3,4110,2,10000,[2178,2327,2493]),
 (23,20):(41,3,4070,2,100000,[21247,22062,25639]),
 (23,42):(0,3,4070,2,1000,[214,224,248]),
 (24,44):(0,3,4045,2,10000,[2097,2168,2451]),
 (25,77):(0,3,4020,1,1000,[202,210,246])
}
def settings(d,n):
    stop,j,cap,r,p,a=TABLE[d,n]
    both=None
    if (d,n)==(11,11):
        both=central(d,1,knots(d,1,n,stop,1))+central(d,2,knots(d,2,n,stop,1))
    return fit(d,j,n,stop,F(cap,10000),[F(h,p)for h in a],r,inner=both)
def floor_sqrt(x):
    q=10**14
    return F(isqrt(x.numerator*q*q//x.denominator),q)
def check_parameters(key,d,j,start,stop,bs,g,inner):
    assert start>F(d+1,2) and (stop==0 or stop>=start)
    p=j+1
    h=d-2*j-1
    assert h>=1 and p<=start
    lo,hi=bs[0],bs[-1]
    assert F(p,d)<lo<hi<1
    assert all(a<c for a,c in zip(bs,bs[1:]))
    assert lo<=(lim_bounds(d,j)[0] if not stop else root_bounds(d,stop,j)[0])
    assert hi>=root_bounds(d,start,j)[1]
    # For each n>=start, the concave q-b/n increases up to the right endpoint.
    # Checking only kappa'<1 would unnecessarily exclude later layers.
    assert (2-slope(d,j,hi))*start>1
    assert 1+kap(d,j,hi)>hi*slope(d,j,hi)
    assert wval(d,j,lo)<=0 if stop==0 else wval(d,j,lo)*stop<=lo
    assert wval(d,j,hi)*start>=hi
    assert g[0]==0 and g[-1]<F(1,2) and all(a<b for a,b in zip(g,g[1:]))
    if len(inner)==4:
        assert (d,j,start,stop)==(11,2,11,0)
        lo1,hi1=interval(d,1,start)
        assert lim_bounds(d,1)[0]==lim_bounds(d,2)[0]==F(6,11)
        c0=F(6,11)
        assert kap(d,2,c0)==kap(d,1,c0)
        assert slope(d,2,c0)>slope(d,1,c0) and slope(d,2,hi)<1
        assert slope(d,1,hi)<slope(d,2,hi)
        assert F(1,d)/lo1<=inner[0]<inner[1]<=F(18,110)/hi1
        assert inner[1]<inner[2]
        assert lo1>F(2,d) and hi1<hi and wval(d,1,hi1)*start>=hi1
        assert 2*d/(d*hi1+2)>F(3,2) and 2*d/(d*lo1+2)<start
    l,r=inner[-2:]
    assert F(j*(d-j),d*(d-1))/lo<=l<r<=F(p*(d-p),d*(d-1))/hi
    assert 0<l<r<g[-1]
    assert d*p/(d*hi+p)>F(2*j+1,2)
    assert d*p/(d*lo+p)<start and p/(d*lo+p)<F(1,2)
    assert F(j*(d-j),d*(d-1))/lo<p/(d*hi+p)
    assert F(p*(d-p),d*(d-1))/hi>p/(d*lo+p)
    cap=g[-1]
    hmax=((1-floor_sqrt(1-2*cap))/2)**2
    # Natural interval arithmetic using monotonicity of kappa and wval.
    def block(a,c,depth):
        qa=wval(d,j,a);qc=wval(d,j,c)
        k=kap(d,j,c)
        ok=(2*a*a>=(d+1)*qc and
            4*a*(a-qc)>=c+(d-1)*qc and
            a*((1-qc)*cap+a-1)>=(d-1)*k*hmax*max(qc,F(0)))
        if ok:return 1
        if depth==0:raise AssertionError(('interval',key,a,c,qa,qc,k,hmax))
        mid=(a+c)/2
        return block(a,mid,depth-1)+block(mid,c,depth-1)
    return block(lo,hi,20)
def replay(*args):
    if not __debug__:raise RuntimeError('Run without -O')
    key,d,j,start,stop,bs,g,inner=args
    bound=check_parameters(*args)
    total=0;hits=0
    with gzip.open(path(key),'rt',encoding='ascii')as f:
        for prof,b,k,A,Y in systems(d,j,start,bs,g,inner):
            hits+=exact_pair(A,Y,len(A[0]),f)
            total+=1
        assert not f.read()
    print('PASS',key,'laws',total,'atoms',hits,'intervals',bound,flush=True)
    return total
if __name__=='__main__':
    import sys
    ds=list(map(int,sys.argv[1:]))
    for d,start in TABLE:
        if not ds or d in ds:replay(*settings(d,start))
