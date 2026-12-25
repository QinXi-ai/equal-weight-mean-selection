"""Check the early contact domains with the unnormalised branch polynomial."""
from collections import Counter
import csv
from fractions import Fraction as F
from pathlib import Path

from finite_bridge_core import verify


def data(name):
    with Path(f'finite_bridge_{name}.csv').open(encoding='ascii') as stream:
        r=csv.reader(stream)
        next(r)
        yield from r


def core_sizes():
    total=0
    for e in (-1,0):
        for mode in ('terminal','high','cut'):
            total+=verify(mode,e,lo=F(1,256),hi=F(1,100))
    print('PASS supplementary L in [100,256]',total,'leaf boxes',flush=True)


def entry(d,h,m,lo,hi,a,b,stats):
    """P(X,z)=0 is quadratic in X and increasing in z for X positive."""
    assert 4<=h and 2*h<=d and 2*h-1<=m<=min(d,lo)
    assert hi is None or lo<=hi
    assert h+1<a<=b<=m
    j=h-1
    D=d-2*h+1
    u=d-h
    # Exact pair of integers for X(J). No dependence on cutoff() or X_interval().
    def point(J):
        r,s=J.numerator,J.denominator
        return h*(u*r+j*s),u*s+j*r
    def poly(X,z):
        p,q=X
        r,s=z
        return (j*p*p-2*h*u*p*q+h*u*(u+1)*q*q)*s+h*D*r*p*q
    def derivative(X,z):
        p,q=X
        r,s=z
        return 2*j*p*s-h*(2*u*s-D*r)*q
    lower=point(a)
    upper=point(b)
    zlo=(0,1) if hi is None else (1,hi)
    zhi=(1,lo)
    assert h*lower[1]<lower[0] and upper[0]<d*upper[1]
    assert lower[0]*upper[1]<=upper[0]*lower[1]
    assert derivative(upper,zhi)<0
    assert poly(lower,zlo)>=0 and poly(upper,zhi)<=0
    # k0 >= m iff X(1/lo) <= (d-m)*lo/(m-1). The latter point
    # may lie beyond the monotonicity interval, in which case use its right end.
    p,q=(d-m)*lo,m-1
    assert p*upper[1]>=upper[0]*q or poly((p,q),zhi)<=0
    stats['intervals']+=1
    stats['infinite right endpoints']+=hi is None
    stats['tie at lower endpoint']+=poly(lower,zlo)==0
    stats['tie at upper endpoint']+=poly(upper,zhi)==0


def main():
    if not __debug__:raise RuntimeError('Use assertions')
    core_sizes()
    stats=Counter()
    used=set()
    for d,h,m,lo,hi,kind in data('cells'):
        d,h,m,lo=map(int,(d,h,m,lo))
        assert kind in ('plain','signed')
        assert m in (2*h-1,2*h) and 7<=m<=256
        used.add(m)
        entry(d,h,m,lo,int(hi) if hi else None,m-1,m,stats)
        stats['initial rows']+=1
        stats['initial above 100']+=m>100
    allcores=set()
    for group in ('switch','extension'):
        cores=[(int(h),int(m),F(a),F(b)) for h,m,a,b,*rest in data(group+'_cores')]
        allcores.update(cores)
        for d,h,m,lo,hi,kind,index in data(group+'_cells'):
            d,h,m,lo,index=map(int,(d,h,m,lo,index))
            assert kind in ('plain','signed') and 0<=index<len(cores)
            h0,m0,a,b=cores[index]
            assert (h,m)==(h0,m0)
            entry(d,h,m,lo,int(hi) if hi else None,a,b,stats)
            stats[group+' rows']+=1
    for d,n,h,method,mode,m,a,b in data('anchor_cells'):
        d,n,h=map(int,(d,n,h))
        assert 2<=h<=n and 2*h<=d
        if method=='whole':
            assert not any((mode,m,a,b))
            # X >= d+1-n by comparing the smaller root to this integer.
            v=d+1-n
            u=d-h
            D=d-2*h+1
            assert 2*(h-1)*n*v<=h*(2*n*u-D)
            assert (h-1)*n*v*v-h*(2*n*u-D)*v+n*h*u*(u+1)>=0
            stats['geometric only']+=1
            continue
        assert method=='exchange'
        m,a,b=int(m),F(a),F(b)
        if mode=='base':
            assert m in (2*h-1,2*h) and (a,b)==(m-1,m) and 7<=m<=256
            used.add(m)
        else:
            assert mode=='switch' and (h,m,a,b) in allcores
        entry(d,h,m,n,n,a,b,stats)
        stats['anchor '+mode]+=1
    print('PASS exact branch polynomial',dict(stats),'base L range',min(used),max(used))


if __name__=='__main__':main()
