"""Independent high precision moment substitutions and sparse-law checks.

This file does not certify boxes. It checks identities against the original
one-anchor moments and verifies the sparse interpolation on sample vectors.
The actual proof is the interval replay plus the accompanying argument.
"""
from csv import DictReader
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path
from random import Random
from collections import Counter

getcontext().prec=80
TOL=D('1e-51')
ZERO=D(0)
ONE=D(1)
gen=Random(238019)


def dec(x):
    if isinstance(x,str):x=F(x)
    if isinstance(x,F):return D(x.numerator)/x.denominator
    return D(x)


def eq(x,y):
    assert abs(x-y)<TOL*(1+abs(x)+abs(y)),(x,y)


def sparse_example(q,w):
    """Construct the exclusive/0-1-2 interpolation, then add fresh successes."""
    m=len(q)
    assert all(0<=w[i]<=q[i]<=1 for i in range(m)),[
        (i,q[i],w[i]) for i in range(m) if not 0<=w[i]<=q[i]<=1]
    r=[w[i]/(1-q[i]+w[i]) if q[i]<1 or w[i]>0 else ZERO for i in range(m)]
    d=[x-y for x,y in zip(q,w)]
    delta=sum(r)-1
    assert all((m-1)*x<=1+TOL for x in r)
    cross=sum((1-r[i]-r[j])*d[i]*d[j] for i in range(m) for j in range(i))
    if delta<=0:
        theta=ZERO
    else:
        B=delta*sum(d)
        assert B+cross+TOL>=delta
        theta=2*delta/(B+(B*B+4*delta*cross).sqrt())
    assert -TOL<=theta<=1+TOL
    b=[theta*x for x in d]
    p=[r[i]+(1-r[i])*b[i] for i in range(m)]
    c=[r[i]*(1-b[i]) for i in range(m)]
    pairs={(i,j):p[i]*p[j]-c[i]*c[j] for i in range(m) for j in range(i)}
    single=[p[i]-sum(mass for pair,mass in pairs.items() if i in pair) for i in range(m)]
    empty=1-sum(single)-sum(pairs.values())
    assert min([empty,*single,*pairs.values()])>=-TOL
    add=[(x-y)/(1-y) if y!=1 else ZERO for x,y in zip(d,b)]
    for i in range(m):
        eq(p[i]+(1-p[i])*add[i],q[i])
        for j in range(i):
            u=pairs[i,j]
            v=u+(p[i]-u)*add[j]+(p[j]-u)*add[i]+(1-p[i]-p[j]+u)*add[i]*add[j]
            eq(v,q[i]*q[j]-w[i]*w[j])
    return delta>0


def branch(d,n,h):
    z=ONE/n if n else ZERO
    aa=h*(2*(d-h)-(d-2*h+1)*z)
    cc=h*(d-h)*(d-h+1)
    X=(aa-(aa*aa-4*(h-1)*cc).sqrt())/(2*(h-1))
    b=X/d
    al=1+b*z
    def mu(x):return x*(b-al*x)/(1-2*x)
    def target(x,y):
        return d*(d-1)*(x*mu(y)+y*mu(x)-al*x*y)
    return X,mu,target


def first_thin(X,k,h):
    ta=h/(X+h)
    def f(x):
        return x*(2*ta*(1-ta)-x)/(ta*ta*(1-2*x))
    return lambda x:k*f(x),lambda x,y:k*(k-1)*f(x)*f(y)


def first_twin(X,H):
    m=H+1
    j=H-1
    l=H/(X+H)
    r=m/(X+m)
    def L(x,t):
        return x*(2*t*(1-t)-x)/(t*t*(1-2*x))
    R=L(l,r)
    R1=-2*l*(l-r)*(1-l-r)/(r*r*(1-2*l)**2)
    # Lower-contact derivatives obtained directly after inserting
    # W=L_upper-Y in the two polynomial equations.
    a=(m*H*R*R-j*H)/(2*(H*R-j))
    v=(m*R-a)*H*R1/(H*R-j)
    def P(x):return (a-v)*L(x,l)+v*x/l
    def W(x):return L(x,r)-P(x)/m
    def U(x,y):return m*H*(P(x)*P(y)/(m*m)-W(x)*W(y))
    for t,k in ((l,j),(r,H)):
        eq(U(t,t)-2*k*P(t)+k*(k+1),ZERO)
    return P,U,W


def residual(d,X,h,m,mu,target,P,U):
    # Use two actual, unequal abscissae to recover the determinant.
    x=h/(X+h)
    y=x*D('0.79')
    def matrix(s,a,b):
        return ((d*mu(a)-s*P(a))*(d*mu(b)-s*P(b))*(m-1)/m
                -(1-s)*(target(a,b)-s*U(a,b)))
    def det(s):
        return matrix(s,x,x)*matrix(s,y,y)-matrix(s,x,y)**2
    # The determinant vanishes at 1. The quotient is quadratic for a
    # thinning layer, cubic for a full-rank two-contact component.
    C=det(ZERO)
    y0=2*det(D('0.5'))
    y1=2*det(D('-0.5'))/3
    A=2*(y0+y1-2*C)
    l=y0-y1
    E=(4*(det(D('0.25'))/D('0.75')-C-A/16)-l)*D(-16)/3
    B=l-E/4
    s=ZERO
    for _ in range(18):
        s-=(((E*s+A)*s+B)*s+C)/((3*E*s+2*A)*s+B)
    assert 0<s<1
    eq(det(s),ZERO)
    def Y(u):return (d*mu(u)-s*P(u))/(m*(1-s))
    den=(matrix(s,x,x)*m*(m-1)).sqrt()*(1-s)
    def W(u):return matrix(s,x,u)/den
    return s,Y,W


def mixtures(path,stats):
    with Path(path).open(encoding='ascii') as f:
        for i,row in enumerate(DictReader(f)):
            d,n,h,m=map(int,(row['d'],row['lo'],row['h'],row['m']))
            n1=int(row['hi_empty_means_infinity'] or 0)
            method=row.get('method','twin')
            if method=='rotate':
                stats['rotate checked separately']+=1
                continue
            for b in sorted({n,n1}):
                X,mu,target=branch(d,b,h)
                if method=='thin':
                    H=h
                    P,U=first_thin(X,int(row['k']),h)
                else:
                    H=int(row['lower_contact'])
                    P,U,V=first_twin(X,H)
                t=H/(X+H)
                cap=dec(row['cap']) if row['cap'] else 2*t*(1-t)
                s,Y,W=residual(d,X,h,m,mu,target,P,U)
                stats[method+' endpoints']+=1
                x0=h/(X+h)
                s0=m*Y(x0)
                eq(m*(m-1)*(Y(x0)**2-W(x0)**2)-2*(h-1)*s0+h*(h-1),ZERO)
                for x,y in ((x0,cap/3),(cap/4,cap*D('0.81')),(cap,cap/2)):
                    eq(s*P(x)+(1-s)*m*Y(x),d*mu(x))
                    eq(s*U(x,y)+(1-s)*m*(m-1)*(Y(x)*Y(y)-W(x)*W(y)),target(x,y))
                    assert abs(W(x))<=min(Y(x),1-Y(x))+TOL
                    stats['pair moments']+=1
                if method=='twin' and i%23==0:
                    for indices in ([t]*(H+1),
                        [t*(1+D(gen.randrange(-12,13))/100) for _ in range(H+1)],
                        [cap*gen.randrange(0,100)/100 for _ in range(H+1)],
                        [ZERO]+[t]*H,[cap]*2+[t]*(H-1)):
                        upper=(H+1)/(X+H+1)
                        inputs=[upper if V(x)<0 else x for x in indices]
                        q=[1-P(x)/(H+1) for x in inputs]
                        w=[V(x) for x in inputs]
                        for j,x in enumerate(inputs):
                            if x==upper:
                                eq(w[j],q[j])
                                w[j]=q[j]
                        rare=sparse_example(q,w)
                        stats['sparse interpolation' if rare else 'exclusive']+=1
                        # Apply the binary channel to first moments and
                        # cross covariances in the original orientation.
                        for j,x in enumerate(indices):
                            if V(x)>=0:continue
                            y=P(x)/(H+1)
                            r=V(x)/w[j]
                            a,b=y-r*(1-q[j]),y+r*q[j]
                            assert -TOL<=b<=a<=1+TOL
                            eq(q[j]*a+(1-q[j])*b,y)
                            eq((b-a)*w[j],V(x))
                            stats['negative refresh']+=1


def exchange(stats):
    for _ in range(500):
        n=gen.randrange(9,600)
        A=F(gen.randrange(2,10*(n-1)),10)
        x=F(gen.randrange(1,50),100)
        b=F(gen.randrange(62,99),100)
        z=F(gen.randrange(-10,100),100)
        S=A+x
        a,b0=F(-2)*b,S*z-2*b*x
        lhs=a*a/(b*(1/x+1/A))+b0*b0/(b*S*(1-S/n))
        rhs=4*b*x*A/S+(z-2*b*x/S)**2/(b*(1/S-F(1,n)))
        assert lhs==rhs
        stats['orthogonal projections']+=1


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    stats=Counter()
    exchange(stats)
    for path in sys.argv[1:]:mixtures(path,stats)
    print('PASS independent substitutions',dict(stats))
