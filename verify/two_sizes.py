"""Scalar certificate for two proposal sizes at an adjacent-layer contact.

All mathematical tests use outward dyadic intervals. Float conversions are for
reporting only. The certificate concerns the full lower cube of low labels.
"""
from fractions import Fraction as F
from outward import I
from math import isqrt


def check(cond,label):
    if not cond:raise ValueError(label)


def terminal(h,c,L,M,wide=False):
    """h=j+1, c is 1/(1+effective size). Return scaled A,G,K and the checks."""
    if not __debug__:raise RuntimeError('Run without -O')
    assert isinstance(h,int) and isinstance(L,int) and isinstance(M,int)
    assert h>=3 and 2*h-2<=L<=2*h and L<M
    if wide:assert M<=2*h
    j=h-1
    c=I(c)
    P=h*(1-c)
    ls=[L,M]
    cs=[I(1)/(l+1) for l in ls]
    rho=[I(l-1)/l for l in ls]
    w=(c-cs[1])/(cs[0]-cs[1])
    check(w>0 and w<1,'mixture')
    weight=[w,1-w]
    K=1/sum(x/r for x,r in zip(weight,rho))
    pi=[w0*K/r for w0,r in zip(weight,rho)]
    T=[(I(h)*(l+1-h)/l).sqrt()for l in ls]
    b=[(l-1)/K for l in ls]
    Y=[h*(1-2*t)/K for t in cs]
    Z=[v*(1-2*t)/K for v,t in zip(T,cs)]
    r=[y-P for y in Y]
    V=(P**2-j*(2*P-h)/K).sqrt()
    A=V/c
    G=P+V*(A-V)/P
    check(A>G and G>P and V>0 and c<I(1)/2,'terminal domain')
    check(r[0]<0 and r[1]>0,'ordered proposal sizes')
    norm=V**2-r[0]*r[1]
    N=[(V*Z[i]-r[i]*Z[1-i])/norm for i in range(2)]
    check(N[0]>0 and N[1]>0 and N[0]>N[1]*G/A,'positive coefficients')
    check(P<b[1] and N[0]*T[1]>1,'second root')
    C=-sum(pi[i]*b[i]*r[i]*(1-T[i]*N[1-i])for i in range(2))
    check(C>0,'direction of the mean slack')
    a0=(sum(pi[i]*b[i]for i in range(2))-G)/C
    a1=(A-sum(pi[i]*b[i]*T[i]*N[i]for i in range(2)))/C
    def adjust(i,z):
        shift=r[i]*(a0+a1*z)
        return 1+shift,N[i]*z+N[1-i]*shift
    def polynomial(z):
        m,t=adjust(1,z)
        return b[1]*(m-T[1]*t)*(1-z*z)-(G-A*z)*(m*m-t*t)
    # The cubic has a double zero at V/P. The two endpoint signs are enough.
    check(polynomial(I(0))<0 and polynomial(G/A)<0,'factor signs')
    for i in range(2):
        check(adjust(i,G/A)[1]>0,'upper signed bound')
        if wide:check(adjust(i,I(0))[1]>=0,'lower signed bound')
    return dict(h=h,c=c,L=L,M=M,A=A,G=G,K=K,P=P,V=V,C=C,N=N,T=T,b=b,r=r,pi=pi,w=w,
                a0=a0,a1=a1)


def branch(d,h,q):
    """Scaled A=d*b and c using q=1/n, including the formal limit q=0."""
    q=I(q)
    j=h-1
    D=d-2*h+1
    assert j>=2 and D>=1 and q>=0
    root=(h*D*((d-h)*(1-h*q)+h*D*q**2/4)).sqrt()
    B=(h*(d-h)-h*D*q/2-root)/j
    alpha=1+B*q/d
    g=d*alpha-B
    x=h/(B+h)
    P=B*x+(B-g)*x*x/(1-2*x)
    c=1-P/h
    check(B>g and g>0 and x>0 and x<I(1)/2,'start domain')
    check(P>j and P<h,'adjacent stratum')
    return B,c,x


def certify(d,n,h,lo=None,hi=None):
    """None for n denotes the limit. An integer h denotes the upper layer."""
    if not __debug__:raise RuntimeError('Run without -O')
    assert n is None or (n>=h and isinstance(n,int))
    B,c,t=branch(d,h,F(1,n) if n is not None else 0)
    cap=min(d,n)if n else d
    l=2*h-2 if lo is None else lo
    u=min(2*h+1,cap)if hi is None else hi
    check(l<u<=cap,'capacity')
    data=terminal(h,c,l,u)
    check(B>=data['A'],'flow length')
    data.update(d=d,n=n,B=B,t=t)
    return data


def single(d,n,h,L):
    """Exact rational c=1/(L+1) when the branch discriminant is a square."""
    j=h-1
    D=d-2*h+1
    assert 2*h-2<=L<=min(n,d) and D>0
    f=h*D*(4*n*(d-h)*(n-h)+h*D)
    r=isqrt(f)
    check(r*r==f,'nonrational branch')
    B=F(h*(2*n*(d-h)-D)-r,2*n*j)
    g=d+B/n-B
    t=F(h)/(B+h)
    p=B*t+(B-g)*t*t/(1-2*t)
    check(B>g>0 and p==F(h*L,L+1),'single size')
    check(B*B>=h*(L+1-h)*L,'single flow length')
    return d,n,h,L


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    cases=[(20,10,4),(21,50,4),(50,20,8),(1000,200,65),(5000,1000,186)]
    for arg in cases:
        z=certify(*arg)
        print('PASS lower cube',arg,'support <=',z['M'],'t* approx',float(z['t']),
              'A terminal',float(z['A']),'A initial',float(z['B']),flush=True)
    assert single(19,12,4,7)==(19,12,4,7)
    print('PASS rational single-size transfer',flush=True)


if __name__=='__main__':tests()
