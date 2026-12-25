"""Rational joint support bounds after activation and two-color rounding.

The input M is an upper bound on actual mass.  Both discrepancies refer
to a single sampling law.  See REVIEW_ACTIVATION_ZH.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from sys import argv

from review_activation import activation
from review_fixed_weight import shifted, single
from review_local_mass import spec, up, ceil


def scaled(x):
    return -int((-x*10**5)//1)


def radius(v,r,s):
    """s is extra room over the symmetric radius, r bounds v/min(m,n-m)."""
    assert v>=0 and r>=0 and s>=0
    return ceil(max(up(v),r)+s)


def weight(B,d,v,r,t):
    """After an integer innovation bounded in modulus by 1+t."""
    assert t>=r and t*t>=v and B>=0 and d>=0
    if not d:
        return B
    assert t>0
    return ceil(max(up(B*B+d*d*v),B+d*max(v/t,r))+d)


@lru_cache(None)
def residual(n,k):
    """Long-group error at a fixed n for an upper bound k on selected count."""
    cap=F(0)
    for j in range(1,min(k,n//2)+1):
        d,r=divmod(n,j)
        cap=max(cap,single(n,r*(d+1))/(d*(d+1)))
    return ceil(cap)


@lru_cache(None)
def tail(nlo,nhi,q,s,f):
    """Count cap and long-group residue, uniformly for nlo<=n<=nhi."""
    assert 0<=nlo<=nhi and 0<=f<1
    cap=0
    err=F(0)
    for n in range(nlo,nhi+1):
        v=q*n*(1-q)
        t=radius(v,(1-q)/(1-f),s)
        k=int((q*n*(1+f)+1+t)//1)
        cap=max(cap,min(k,n//2))
        err=max(err,residual(n,k))
    return cap,err


def joint(L,q,a,K,gamma,A0,A1,s=F(0),stride=8):
    """Uniform upper bounds for any active count through L.

    A0 and A1 are activation errors already multiplied by q.  The count
    split x<=y obeys x+y<=q*L.  s is an optional amount of extra room
    in each innovation.
    """
    assert L>=0 and 0<q<=F(1,4) and 0<=a<=1 and K<1 and gamma<1
    assert stride>=1 and s>=0
    T=max(F(1),q*L)
    c=1-q
    A=lambda x: c-K*(x-q)
    assert A(T)>0 and min(A(1),T*A(T))>=F(1,2)
    assert 1+gamma<=F(4,3)
    R=1+a
    # If y<1/2 there are fewer than 1/q active labels, so the
    # singleton-pair construction is available for q=1/k only after
    # checking the worst row sum.
    k=int(1/q)
    assert k*q==1
    assert (2*((k-1)//2)-1)*q*(1+gamma)<=1
    U0=A0+2
    U1=A1+2+a
    worst=None
    for lo in range(0,L//2+1,stride):
        hi=min(L//2,lo+stride-1)
        big=L-lo
        if big*q<F(1,2):
            continue
        x,y=q*hi,q*big
        rate=ceil(gamma*y/A(q*lo)) if hi else F(0)
        v1=x*c
        t1=radius(v1,c,s)
        D1=t1+1 if hi else F(0)
        f=ceil(gamma*D1/A(x))
        assert f<1 and (1-f)*(1/q-1-f)>=2*c
        v2=y*c
        r=c/(1-f)
        t2=radius(v2,r,s)
        D2=t2+1
        C=ceil(A0+(1+rate)*D1+D2)
        W1=weight(A1,1+rate,v1,c,t1) if hi else A1
        W2=weight(W1,F(1),v2,r,t2)
        # Given count outcomes, bound the residual due to assigning
        # the long groups and the total number of representatives.
        k1,e1=tail(lo,hi,q,s,F(0))
        k2,e2=tail(max(lo,(k+1)//2),big,q,s,f)
        t=min(k1+k2,int((T+C-A0)//1))
        B=ceil(W2/R+e1+e2)
        W=ceil(R*shifted(t,B))
        if W>U1:
            worst=(lo,hi,t,scaled(e1+e2),scaled(W2))
        U0=max(U0,C)
        U1=max(U1,W)
    return ceil(U0),ceil(U1),worst


def bounds(R,M,j,k=6,s=F(0),stride=8,external=None):
    p=spec(R)
    assert R>=15 and M>0
    q=F(1,k)
    b,pi,sig=p['b'],p['pair'],p['sig']
    a=sig/p['g']
    assert k*(1+sig)*p['tau']<=1
    P=(1+sig)*M
    K=pi/b**2
    gamma=max(p['z']/R**2,pi/(F('3.52')*b))
    if external is None:
        D0,D1=activation(k,P,a,F(1),j)
        A0,A1=ceil(D0*q),ceil(D1*q)
    else:
        A0,A1=external
    L=int(((P+A0)/q)//1)
    C,W,worst=joint(L,q,a,K,gamma,A0,A1,s,stride)
    return dict(L=L,A0=A0,A1=A1,U0=C,U1=W,worst=worst)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    for M in (list(map(int,argv[1:])) or (5,10,15,20,25,30,35)):
        choices=[]
        for j in (4,5,6,7,8):
            for s in (F(0),F(1,2),F(1)):
                v=bounds(15,F(M),j,s=s)
                choices.append((max(v['U0'],v['U1']),j,s,v))
        assert choices
        _,j,s,v=min(choices)
        print("PASS r>=15 M<=",M,"bins",j,"extra",s,"active",v['L'],
              "per 1e5 upper",{i:scaled(v[i]) for i in ('A0','A1','U0','U1')},
              "worst",v['worst'],flush=True)
