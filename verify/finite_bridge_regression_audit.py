"""Cross-check the conditional group certificates on the original x-axis."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from random import Random
import sys
from outward import I
from finite_bridge_strata_audit import prod,lin,nonnegative,restriction
from finite_bridge_atomic_audit import inspect
from finite_bridge_regression import parameters,Joint
from finite_bridge_regression_rows import read


def evaluate(X,t):
    if len(X)==1:return X[0]
    return evaluate([(1-t)*a+t*b for a,b in zip(X,X[1:])],t)


def geometry(obj,z,x=F(0),B=F(1)):
    _,g,ss,y,dy,w,dw=obj
    y,dy=y+x*w,dy+x*dw
    w,dw=w*I(B).sqrt(),dw*I(B).sqrt()
    U=[I(0),2*z/(1-g)]
    G=[I(1),I(1-2*z)]
    A=[(1+g)*y-g*dy+(g*dy-y)*u for u in U]
    C=[(1+g)*w-g*dw+(g*dw-w)*u for u in U]
    G2=prod(G,[I(1)]*2)
    for sign in (1,-1):
        P=lin(1,A,sign,C)
        nonnegative(P)
        nonnegative(lin(1,G2,-1,prod(P,U)))
    N=prod(prod(C,C),U)
    Y=prod(A,U)
    q=lin(1,G2,-1,Y)
    H=lin(1,prod(A,q),1,N)
    nonnegative([v-F(1,1<<47) for v in H])
    return (C,G2,Y,q,H,N,G)


def rank(coef,R,v):
    C,G2,Y,q,H,N,G=coef
    CG=prod(C,G)
    nonnegative(lin(R,H,-1,N))
    assert v>=F(1,2)
    L=lin(v,H,1,N)
    U=lin(1-v,H,-1,N)
    nonnegative(lin(4,prod(L,U),-1,prod(prod(CG,CG),[I(1)]*3)))


def polynomial(obj,rec,cert,stats,widths=None):
    d,n,h,H,m,z0,tool=rec
    z,R,Q,M,P,qmax,groups=cert
    K=len(groups)
    G0=geometry(obj,z)
    C,G2,Y,q,H,N,G=G0
    rank(G0,R,(m-1)*R+K*(Q-R))
    for row in (C,lin(Q,H,-1,N),lin(M,H,-1,prod(C,q)),lin(P,H,-1,prod(C,Y)),
                lin(qmax,G2,-1,q)):
        nonnegative(restriction(row,z0/z,False))
    for k,(a,b,c,segments) in enumerate(groups,1):
        assert 0<k*Q<=F(1,2)
        assert c>=0 and (a-1)*(1-k*Q)>=(1+c)*k*Q
        low=-M*k/(1-k*Q)
        for hi,B,L,U in segments:
            assert hi>low and B>0
            # Check the quadratic upper contact by its endpoint derivatives.
            for t in (low,hi):
                assert B>=a+t*(b-c*t)
            if 2*c*low<b<2*c*hi:
                assert 4*c*(B-a)>=b*b
            rank(geometry(obj,z0,low,B),L,max(F(1,2),(m-1-k)*L))
            rank(geometry(obj,z0,hi,B),U,max(F(1,2),(m-1-k)*U))
            stats['intervals']+=1
            low=hi
        if widths is None:
            assert low*(1-k*Q)>=k*P or (k*qmax<=1 and low*(1-k*Q)>=2*P)
        else:
            assert len(widths)==K and 1<=widths[k-1]<=k
            assert low*(1-k*Q)>=widths[k-1]*P
        stats['groups']+=1


def algebra():
    rng=Random(22381)
    groups=labels=branches=0
    for k in range(1,13):
        for _ in range(25):
            q=[F(rng.randint(1,10),24*k) for j in range(k)]
            p=[1-v for v in q]
            c=[min(u,v)*F(rng.randrange(1,10),10) for u,v in zip(q,p)]
            D=[u*v+w*w for u,v,w in zip(q,p,c)]
            r=[x/y for x,y in zip(c,D)]
            R=sum(v*t for v,t in zip(r,c))
            assert R<F(1,2)
            law={tuple((i,j)):q[i]*q[j]-c[i]*c[j] for i in range(k) for j in range(i)}
            for i in range(k):
                law[(i,)]=q[i]-sum(w for s,w in law.items() if i in s)
            law[()]=1-sum(law.values())
            assert min(law.values())>=0
            shift={s:sum(r[i]*(p[i]-int(i not in s)) for i in range(k))/(1-R) for s in law}
            assert sum(w*shift[s] for s,w in law.items())==0
            gamma=sum(w*shift[s]**2 for s,w in law.items())
            assert gamma==R/(1-R)
            for i in range(k):
                assert sum(w*shift[s] for s,w in law.items() if i not in s)==-c[i]
                for j in range(i):
                    assert sum(w for s,w in law.items() if i not in s and j not in s)==p[i]*p[j]-c[i]*c[j]
            u,v,w,z=F(2,5),F(1,4),F(1,7),F(1,9)
            assert sum(t*((u+shift[s]*w)*(v+shift[s]*z)-(1+gamma)*w*z)
                       for s,t in law.items())==u*v-w*z
            groups+=1
            labels+=k
            branches+=len(law)
    print('PASS explicit sparse laws and affine regression moments',groups,labels,branches,flush=True)


def audit(idx):
    stats=Counter()
    for rec,joint,cert,boxes in read(idx):
        d,n,h,H,m,z0,tool=rec
        obj=parameters(d,n,h,H,m)
        polynomial(obj,rec,cert,stats)
        if boxes:
            assert joint
            guard=Joint(d,n,obj[0])
            def additional(a,c,z,u,rhs,den):
                lo,hi,var,Z=guard.dispersion_info(a,c,z,u)
                stats['atoms']+=inspect(d,n,guard.lam,a,c,z,u,hi,var,Z,
                                        max(F(0),rhs/den),boxes[a,c,z,u])
                stats['rectangles']+=1
                return 'inspected'
            guard.additional=additional
            for key in boxes:assert guard.spread(*key)=='inspected'
        stats['cells']+=1
    print('PASS independent regression spectra and counts',idx,dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    for idx in sys.argv[1:]:
        if idx=='algebra':algebra()
        else:audit(idx)
