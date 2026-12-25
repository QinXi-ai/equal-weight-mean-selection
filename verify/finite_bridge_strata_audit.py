"""Cross-check balanced candidate laws without calling the search routine.

All group sizes are checked with integers. The spectral inequalities are
checked using ordinary Bernstein coefficients on the x-axis, independently
of the homogeneous test in the search. The count duals are re-evaluated
on every integer atom. This audit supplements the full geometry replay.
"""
import sys
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from random import Random
from outward import I
from finite_bridge_strata import parameters,required
from finite_bridge_strata_guard import caps,square_bound,stratified,Joint
from finite_bridge_strata_rows import read
from finite_bridge_atomic_audit import inspect


def group(d,m):
    result=[]
    for k in range(1,d+1):
        # Moments scaled by d(d-1), including E[J(J-1)].
        scale=d*(d-1)
        x=m*k*(d-1)
        y=m*(m-1)*k*(k-1)
        b=min(k,m)
        if b*scale==x:
            left=b
        else:
            left=(b*x-x-y)//(b*scale-x)
        assert 0<=required(d,m,k)<=left<=b
        assert left==required(d,m,k) or k==d
        a=max(0,m+k-d,left)
        assert a*scale<=x<=b*scale
        floor=x//scale
        assert (2*floor+1)*x-floor*(floor+1)*scale<=y+x<=(a+b)*x-a*b*scale
        assert m*scale-x==m*(d-k)*(d-1)
        assert m*(m-1)*scale-2*(m-1)*x+y==m*(m-1)*(d-k)*(d-k-1)
        assert (m-1)*x-y==m*(m-1)*k*(d-k)
        result.append(left)
    return result


def prod(A,B):
    n=len(A)-1
    m=len(B)-1
    out=[I(0)]*(1+m+n)
    for i,a in enumerate(A):
        for j,b in enumerate(B):
            out[i+j]+=a*b*F(comb(n,i)*comb(m,j),comb(n+m,i+j))
    return out


def lin(a,A,b,B):
    assert len(A)==len(B)
    return [a*x+b*y for x,y in zip(A,B)]


def nonnegative(row,depth=28):
    if all(x.lo>=0 for x in row):return
    assert depth>0 and row[0].hi>=0 and row[-1].hi>=0
    left=[]
    right=[]
    while row:
        left.append(row[0])
        right.append(row[-1])
        row=[(a+b)/2 for a,b in zip(row,row[1:])]
    nonnegative(left,depth-1)
    nonnegative(right[::-1],depth-1)


def restriction(row,f,low):
    # Standard de Casteljau restriction at fraction f of the x-interval.
    edge=[]
    while row:
        edge.append(row[0] if low else row[-1])
        row=[a*(1-f)+b*f for a,b in zip(row,row[1:])]
    return edge if low else edge[::-1]


def spectrum(obj,m,profile):
    _,g,ss,y,dy,w,dw=obj
    z,R,C0,conditions=profile
    U=[I(0),2*z/(1-g)]
    G=[I(1),I(1-2*z)]
    A=[(1+g)*y-g*dy+(g*dy-y)*t for t in U]
    C=[(1+g)*w-g*dw+(g*dw-w)*t for t in U]
    G2=prod(G,[I(1),I(1)])
    for sign in (1,-1):
        P=lin(1,A,sign,C)
        nonnegative(P)
        nonnegative(lin(1,G2,-1,prod(P,U)))
    N=prod(prod(C,C),U)
    H=lin(1,prod(A,lin(1,G2,-1,prod(A,U))),1,N)
    nonnegative([v-F(1,1<<47) for v in H])
    nonnegative(lin(R,H,-1,N))
    CG=prod(C,G)
    CGsq=prod(prod(CG,CG),[I(1)]*3)
    nonnegative(lin(4,prod(lin(C0,H,1,N),lin(1-C0,H,-1,N)),-1,CGsq))
    assert C0>=F(1,2) and (m-1)*R>C0
    for L,lo,s in conditions:
        bound=F(C0-(m-L)*R,L-1)
        assert bound>0
        row=lin(bound,H,-1,N)
        nonnegative(restriction(row,s/z,False))
        nonnegative(restriction(row,lo/z,True))


def direct(table,lo,hi,u):
    # Explicit coordinates. Use prefix maxima rather than the run-length fill.
    lower=sorted((a for j,a,b in table for _ in range(j)),reverse=True)
    upper=sorted((min(b,u) for j,a,b in table for _ in range(j)),reverse=True)
    if any(a>b for a,b in zip(lower,upper)):return None
    lo=max(lo,sum(lower))
    hi=min(hi,sum(upper))
    if lo>hi:return None
    unused=sum(lower)
    full=old=F(0)
    top=[]
    for a,b in zip(lower,upper):
        unused-=a
        full+=b
        current=min(hi-unused,full)
        top.append(current-old)
        old=current
    assert sum(top)==hi
    denominator=len(lower)
    rest=lo
    bottom=[]
    for cutoff in upper[::-1]:
        value=min(cutoff,rest/denominator)
        bottom.append(value)
        rest-=value
        denominator-=1
    assert rest==0
    def error(row):
        return sum(v*v/(1-2*v) for v in row)
    return lo,hi,error(bottom),error(top),sum(v*v for v in top)


def water_test():
    rng=Random(151573)
    for _ in range(1000):
        blocks=rng.randint(1,9)
        lower=sorted(rng.choices(range(0,35),k=blocks))
        upper=sorted(rng.choices(range(35,50),k=blocks),reverse=True)
        table=tuple((rng.randint(1,5),F(a,100),F(b,100)) for a,b in zip(lower,upper))
        d=sum(j for j,a,b in table)
        lo,hi=sorted(F(d*rng.randrange(50),100) for j in range(2))
        u=F(rng.randrange(8,50),100)
        assert direct(table,lo,hi,u)==square_bound(table,lo,hi,u)
    print('PASS 1000 uncompressed order-statistic comparisons',flush=True)


def audit(idx):
    stats=Counter()
    for rec,joint,cert,boxes in read(idx):
        d,n,h,H,m,z0,tool=rec
        moments=group(d,m)
        stats['groups']+=d
        obj=parameters(d,n,h,H,m)
        for cap,profile in cert.items():
            spectrum(obj,m,profile)
            table=caps(d,m,cap,profile[-1])
            left=0
            old=(F(0),cap)
            for (num,a,b),(L,lo,s) in zip(table,profile[-1]):
                left+=num
                assert old==(a,b) and moments[left]>=L>moments[left-1]
                old=lo,s
                stats['thresholds']+=1
            assert table[-1]==(d-left,*old)
            stats['profiles']+=1
        cap=max(cert)
        table=caps(d,m,cap,cert[cap][-1])
        lo=sum(a*j for j,a,b in table)
        hi=sum(b*j for j,a,b in table)
        args=(table,(3*lo+hi)/4,(lo+hi)/2,cap)
        assert direct(*args)==square_bound(*args)
        if boxes:
            assert joint
            guard=stratified(Joint)(d,n,obj[0])
            guard.bind(rec,cert=cert)
            def additional(a,c,z,u,rhs,den):
                lo,hi,var,Z=guard.dispersion_info(a,c,z,u)
                stats['atoms']+=inspect(d,n,guard.lam,a,c,z,u,hi,var,Z,
                                        max(F(0),rhs/den),boxes[a,c,z,u])
                stats['rectangles']+=1
                return 'inspected'
            guard.additional=additional
            for key in boxes:assert guard.spread(*key)=='inspected'
        stats['cells']+=1
    print('PASS independent group moments, spectra, count atoms',idx,dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    for idx in sys.argv[1:]:
        if idx=='water':water_test()
        else:audit(idx)
