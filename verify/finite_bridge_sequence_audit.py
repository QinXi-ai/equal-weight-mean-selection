"""Independent normalized Bernstein and sample-design checks."""
import sys
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb
from outward import I
from finite_bridge_strata_audit import prod,lin,nonnegative,restriction
from finite_bridge_atomic_audit import inspect
from finite_bridge_sequence import ranks,geometry_constants,parameters,recursive,Joint
from finite_bridge_sequence_rows import read


def first(d,m):
    # Independent integer feasibility test at fixed first-group size k.
    if m==1:return d
    for k in range(1,d-m+2):
        x=m*k*(d-1)
        y=m*(m-1)*k*(k-1)
        s=d*(d-1)
        b=min(m,k)
        if x>=s and y+x<=(1+b)*x-b*s:
            assert y+x>=(2*(x//s)+1)*x-(x//s)*(x//s+1)*s
            assert m*(m-1)*s-2*(m-1)*x+y==m*(m-1)*(d-k)*(d-k-1)
            assert (m-1)*x-y==m*(m-1)*k*(d-k)
            return k
    raise ArithmeticError((d,m))


def check_ranks(d,m):
    D=d
    M=m
    out=[]
    while M:
        k=first(D,M)
        D-=k
        M-=1
        out.append(d-D)
    assert ranks(d,m)==tuple(out)
    num=[out[0]-1]+[b-a for a,b in zip(out,out[1:]+[d+1])]
    assert geometry_constants(d,m)==(num[0],num[0]+num[1],sum(q*q for q in num[1:]),
                                  sum(q*q for q in num[2:]),max(num[1:]),max(num[2:]))


def group_law(d,m,k):
    b=min(k,m)
    u=F(m*k,d)
    v=u*(1-F(k,d))*F(d-m,d-1)
    top=(u-1)*(b-u)
    p=u//1
    bot=(u-p)*(1+p-u)
    assert bot<=v<=top
    mix=F(0) if bot==top else F(v-bot,top-bot)
    result=defaultdict(F)
    result[p]+=(1-mix)*(p+1-u)
    result[p+1]+=(1-mix)*(u-p)
    if mix:
        result[1]+=mix*(b-u)/(b-1)
        result[b]+=mix*(u-1)/(b-1)
    assert sum(result.values())==1
    return {k:p for k,p in result.items() if p}


@lru_cache(maxsize=128)
def small(d,m):
    if m==1:return {(i,):F(1,d) for i in range(d)}
    if m==d:return {tuple(range(d)):F(1)}
    k=first(d,m)
    out=defaultdict(F)
    for j,p in group_law(d,m,k).items():
        for group in combinations(range(k),j):
            for tail,q in small(d-k,m-1).items():
                for accepted in combinations(tail,m-j):
                    choice=group+tuple(k+i for i in accepted)
                    out[choice]+=p*q/(comb(k,j)*comb(m-1,m-j))
    return dict(out)


def enumerate_small():
    count=0
    for d in range(2,14):
        for m in range(2,d+1):
            check_ranks(d,m)
            dist=small(d,m)
            assert sum(dist.values())==1
            for i in range(d):
                assert sum(p for s,p in dist.items() if i in s)==F(m,d)
                for j in range(i):
                    assert sum(p for s,p in dist.items() if i in s and j in s)==F(m*(m-1),d*(d-1))
            for choice,p in dist.items():
                assert p>0 and len(choice)==m and all(a<b for a,b in zip(choice,ranks(d,m)))
                count+=1
    print('PASS explicit recursive designs d<=13, support atoms',count,flush=True)


def spectrum(obj,m,z0,cert):
    _,g,ss,y,dy,w,dw=obj
    t,A,B,R,Cmid,levels=cert
    z=levels[-1][0]
    U=[I(0),2*z/(1-g)]
    G=[I(1),I(1-2*z)]
    P=[(1+g)*y-g*dy+(g*dy-y)*u for u in U]
    C=[(1+g)*w-g*dw+(g*dw-w)*u for u in U]
    G2=prod(G,[I(1),I(1)])
    for sign in (1,-1):
        block=lin(1,P,sign,C)
        nonnegative(block)
        nonnegative(lin(1,G2,-1,prod(block,U)))
    N=prod(prod(C,C),U)
    H=lin(1,prod(P,lin(1,G2,-1,prod(P,U))),1,N)
    nonnegative([v-F(1,1<<47) for v in H])
    T=prod(prod([I(-t),I(z-t)],[I(-t),I(z-t)]),H)
    loss=lin(R,H,-1,N)
    elevated=prod(loss,[I(1)]*3)
    nonnegative(restriction(lin(1,elevated,-A,T),t/z,True))
    nonnegative(restriction(lin(1,elevated,-B,T),t/z,False))
    nonnegative(restriction(lin(Cmid-(m-2)*R,H,-1,N),z0/z,False))
    CG=prod(C,G)
    CGsq=prod(prod(CG,CG),[I(1)]*3)
    def margin(c):
        assert c>=F(1,2)
        return lin(4,prod(lin(c,H,1,N),lin(1-c,H,-1,N)),-1,CGsq)
    nonnegative(restriction(margin(Cmid),z0/z,True))
    for u,c in levels:
        row=restriction(margin(c),z0/z,False)
        nonnegative(restriction(row,(u-z0)/(z-z0),True))


def audit(idx):
    stats=Counter()
    for rec,joint,cert,boxes in read(idx):
        d,n,h,H,m,z0,tool=rec
        obj=parameters(d,n,h,H,m)
        check_ranks(d,m)
        stats['blocks']+=m
        spectrum(obj,m,z0,cert)
        stats['levels']+=len(cert[-1])
        if boxes:
            assert joint
            guard=recursive(Joint)(d,n,obj[0])
            guard.set_profile(rec,cert)
            def additional(a,c,z,u,rhs,den):
                lo,hi,var,Z=guard.dispersion_info(a,c,z,u)
                stats['atoms']+=inspect(d,n,guard.lam,a,c,z,u,hi,var,Z,
                                        max(F(0),rhs/den),boxes[a,c,z,u])
                stats['rectangles']+=1
                return 'inspected'
            guard.additional=additional
            for key in boxes:assert guard.spread(*key)=='inspected'
        stats['cells']+=1
    print('PASS independent recursive moments, spectra, count atoms',idx,dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    for idx in sys.argv[1:]:
        if idx=='small':enumerate_small()
        else:audit(idx)
