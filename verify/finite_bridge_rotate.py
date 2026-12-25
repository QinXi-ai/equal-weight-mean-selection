"""Two affine images of an ordinary-label curve on m candidate positions.

The positive covariance term induced by m<k0 is realized by randomizing
the first moment. The two resulting negative rank-one laws are tested
separately, including the integer contact and both endpoint inequalities.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb
from finite_bridge_geometry import (Geometry, S, X_interval, choose, lower, upper,
                                    load_bands, merged, write_rows, reader, Path)
from finite_bridge_switch import absorb, high, low
from outward import I,UNIT


def plus(*rows):
    q=[I(0)]*max(map(len,rows))
    for r in rows:
        for i,x in enumerate(r):q[i]=q[i]+x
    return q


def mul(*rows):
    q=[I(1)]
    for r in rows:
        v=[I(0)]*(len(q)+len(r)-1)
        for i,a in enumerate(q):
            for j,b in enumerate(r):
                v[i+j]=v[i+j]+a*b
        q=v
    return q


def times(a,row):
    return [a*x for x in row]


def der(row):
    return [i*a for i,a in enumerate(row) if i]


def value(row,x):
    v=I(0)
    for a in row[::-1]:v=v*x+a
    return v


def bern(row,l,r,n=None):
    """Homogeneous coefficients at t=(l+r*z)/(1+z)."""
    if n is None:n=len(row)-1
    assert len(row)<=n+1
    a=[I(1)]
    result=[I(0)]*(n+1)
    for i,x in enumerate(row):
        for j,y in enumerate(a):
            v=x*y
            for k in range(n-i+1):
                result[j+k]=result[j+k]+v*comb(n-i,k)
        a=mul(a,[l,r])
    return result


def halves(row):
    n=len(row)-1
    # u=z/(1+z) becomes u'=z/(2+2*z) in the left half, i.e.
    # P(z/(2+z))*(2+z)^n. Reversal handles the other half.
    return [sum(row[j]*comb(n-j,i-j) for j in range(i+1))*(1<<(n-i))
            for i in range(n+1)]


def positive(row,depth):
    if all(x>=0 for x in row):return True
    if depth==0 or row[0]<0 or row[-1]<0 or sum(row)<0:return False
    return positive(halves(row),depth-1) and positive(halves(row[::-1]),depth-1)


def proves(row,l,r,depth=12):
    return positive(bern(row,l,r),depth)


def fraction(num,den,l,r):
    n=max(len(num),len(den))-1
    a,b=bern(num,l,r,n),bern(den,l,r,n)
    if not all(x>0 for x in b):return None
    z=[x/y for x,y in zip(a,b)]
    return I.raw(min(i.lo for i in z),max(i.hi for i in z))


def sharp_peak(num,den,l,r):
    # Use a stationary point only to propose a global bound. The final
    # polynomial test proves it without assuming a unique maximum.
    deriv=plus(mul(der(num),den),times(-1,mul(der(den),num)))
    a,b=l,r
    for _ in range(27):
        mid=(a+b)/2
        if value(deriv,mid)>0:a=mid
        else:b=mid
    t=(a+b)/2
    cap=high(value(num,t)/value(den,t)+F(1,1<<42))
    diff=plus(times(cap,den),times(-1,num))
    if proves(diff,l,r,26):return cap
    return None


def slice_bound(m,Y,D,R,r,log=None):
    """Use the three-layer law and diagonal projection with r_i=w_i/D_i."""
    yl,yu=low(Y),high(Y)
    rm,rp=low(r),high(r)
    span=high(rp-rm)
    if not (rm>0 and rp<1):return None
    f=low((1+(1-rp*rp).sqrt())/2)
    if R<=f:return -1
    if not R<1:return None
    T0=max(low(m*low(D)),low(f/rp**2))
    T1=min(high(m*high(D)),high(R/rm**2))
    if T1<T0:return -1
    if not T0>0:return None
    t0=low(T0.sqrt())
    t1=high(T1.sqrt())
    Z=high(t1*span/2)
    v0=low(T0*(1-R))
    v1=high(T1*(1-f+Z**2))
    if log is not None:log.append(('hard',Y,D,r,R,T0,T1,v0,v1))
    if not (v0>0 and v1<F(1,2)):return None
    slack=high((F(1,512)+max(I(0),high(v1-F(1,4)))/8)*
               (2+2*v1/(F(3,4)-v1)))
    fac=high(1+slack/v0)
    W=high(fac*Z**2/(1-R+Z**2))
    osc=high(span*(fac/(1-R)).sqrt())
    S=high((T1-v0).sqrt())
    A1=high(S*span/v0)
    A2=high(S*Z/v0)
    B1=high(F(3,2)/T0+A1)
    B2=high((F(9,4)/T0+A2**2).sqrt())
    D=high(D)
    q=high(D/T0)
    b=low(1-2*q)
    if not b>0:return None
    E=max(high(1-2*yl),high(2*yu-1))
    U=high(B1*E+D*B1**2)
    mean=high(E*t1*B2+D*B2**2)
    tr=low(T0-D*R-mean)
    C2=high((E*B2+D*B1*(F(3,2)/t0+A2))/b)
    bar=high(mean/T0+2*q*C2/t0)
    err=high((U+q*bar)/b)
    if log is not None:log.append(('guard',W,osc,B1,B2,C2,bar,err))
    if not (bar<1 and err<1):return None
    T=low(T0*(1-bar))
    L=low(1-err)
    rad=high((err+bar)/(L*T.sqrt()))
    norm=high(C2/(T*L).sqrt())
    return absorb(m,T,high(D*(1+err)),low(yl-D*B1),high(yu+D*B1),
                  tr,W,osc,L,rad,norm,log)


def rank(m,h,tstar,cap,A,C,log=None):
    # Y=t A(t)/(1-2t), W=t C(t)/(1-2t).
    U=[I(1),I(-2)]
    t=[I(0),I(1)]
    tA=mul(t,A)
    tC=mul(t,C)
    AA=mul(A,A)
    CC=mul(C,C)
    N=mul(t,CC)
    H=plus(mul(A,plus(U,times(-1,tA))),N)
    if log is not None:log.append(('curve',m,h,A,C,tstar,cap))
    if not all(proves(p,I(0),cap) for p in
               (C,plus(A,times(-1,C)),plus(U,times(-1,tA),times(-1,tC)))):
        return None
    # Above, Y,W satisfy 0<=W<=min(Y,1-Y). H>0 on the whole interval.
    if not (C[0]>0 and value(C,cap)>0 and A[0]>0):return None
    R=sharp_peak(N,H,I(0),cap)
    if R is None or not (m*R<1 and (m-1)*R>=F(1,2)):return None
    B=plus(times((m-1)*R,H),N)
    P=plus(times(4,mul(B,plus(H,times(-1,B)))),times(-1,mul(CC,U,U)))
    if proves(P,I(0),cap):return -1
    for width in (F(1,12),F(1,8),F(1,6),F(1,4),F(1,3)):
        l=low(tstar*(1-width))
        r=high(tstar*(1+width))
        if not (l>0 and r<cap):return None
        if not (proves(P,I(0),l) and proves(P,r,cap)):continue
        Y=fraction(tA,U,l,r)
        W=fraction(tC,U,l,r)
        D=fraction(mul(t,H),mul(U,U),l,r)
        rat=fraction(mul(C,U),H,l,r)
        if any(z is None for z in (Y,W,D,rat)):return None
        if log is not None:log.append(('central',l,r,Y,W,D,rat))
        if not (Y>0 and Y<1 and W>0 and D>0):return None
        # If an exterior coordinate exists but the largest W/D belongs
        # to the central arc, compare the same total to f(max central W/D).
        if not (rat>0 and rat<1):continue
        f=low((1+(1-high(rat)**2).sqrt())/2)
        guard=plus(times(f,H),times(-1,B))
        if not (proves(guard,I(0),l) and proves(guard,r,cap)):continue
        slope=fraction([A[0],2*A[1],-2*A[1]],U,l,r)
        if slope is None or not slope>0:return None
        curvature=(A[1]*C[0]-A[0]*C[1])/high(slope)**3
        if not 2*(m-1)*low(W)*curvature>=1:return None
        # Equal-marginal integer contacts. h-1 is an exact stationary
        # contact and needs only nonnegative second derivative.
        first=max(0,m*Y.lo//UNIT)
        last=min(m-1,m*Y.hi//UNIT)
        raw=times(m*(m-1),mul(t,t,plus(AA,times(-1,CC))))
        mid=times(-2*m,mul(tA,U))
        end=mul(U,U)
        for k in range(first,last+1):
            poly=plus(raw,times(k,mid),times(k*(k+1),end))
            if k==h-1:poly=der(der(poly))
            if not proves(poly,l,r,19):
                if log is not None:log.append(('integer failure',k))
                return None
        return slice_bound(m,Y,D,m*R,rat,log)
    return None


def rotate(d,n,h,m,z,q=F(1),log=None):
    assert 2<=h<n and 2*h<=d and h<=m<=min(d,n) and 0<z<F(1,2) and q>0
    X=X_interval(d,h,F(1,n))
    b=X/d
    alpha=1+b/n
    lam=d*(m-1)*alpha/(m*(d-1))
    # lam is 1/K, with K the multiplier of yy^t - vv^t.
    if not (lam>0 and lam<1 and 2*b>alpha):return None
    K=1/lam
    c=(1-lam).sqrt()
    tstar=h/(X+h)
    pstar=tstar*(b-alpha*tstar)/(1-2*tstar)
    vstar=alpha*tstar-pstar
    if not (vstar>0 and tstar<z):return None
    r=c*pstar/vstar
    if not r<1:return None
    factor=(K/(1-r*r)).sqrt()
    Y0=d*pstar/m
    W0=d*factor*(vstar-r*c*pstar)/m
    if not W0>0:return None
    rho=(Y0-F(h-1,m-1))/W0
    if not rho*rho<1:return None
    U=[b*d/m,-alpha*d/m]
    V=[(alpha-b)*d/m,-alpha*d/m]
    W=times(factor,plus(V,times(-r*c,U)))
    Z=times(factor,plus(times(c,U),times(-r,V)))
    levels=[]
    for sign in (q,-1/q):
        delta=I(sign)/(1-rho*rho).sqrt()
        A=plus(U,times(delta,Z))
        C=plus(W,times(delta*rho,Z))
        level=rank(m,h,tstar,I(z),A,C,log)
        if level is None:return None
        levels.append(level)
    return max(levels)


def thin(d,n,h,m,z,k,log=None):
    """Mix fixed-cardinality retention with one rank-one candidate law."""
    assert 2<=h<n and 2*h<=d and h<=m<=min(d,n) and 0<z<F(1,2)
    assert k in (h-1,h)
    X=X_interval(d,h,F(1,n))
    C=2*X-d-X/n
    tstar=h/(X+h)
    if not (C>0 and tstar<z and z<=2*tstar*(1-tstar)):return None
    L=(d-1)*C
    a=2*X/h
    c=-((X/h-1)**2)
    K=I(F(m-1,m))
    delta=k*(k-1)
    # det(G)/(1-s) = D0 + D1*s + D2*s^2. The bilinear
    # contractions are with adj(Q), Q=L[[1,1],[1,0]].
    ll=L*c*(c-2*a)
    lp=L*(c*C-c*X-a*C)
    pp=L*C*(C-2*X)
    D0=-L**2-K*pp
    D1=L**2-delta*ll+K*(2*k*lp+delta*(X*c-C*a)**2)
    D2=(delta-K*k*k)*ll
    disc=D1**2-4*D0*D2
    if not (D0<0 and D1>0 and D2<0 and disc>0):return None
    s=-2*D0/(D1+disc.sqrt())
    if not (s>0 and s<1):return None
    u=X-s*k*a
    v=C-s*k*c
    G00=K*u*u-(1-s)*(L-s*delta*a*a)
    G01=K*u*v-(1-s)*(L-s*delta*a*c)
    if not G00>0:return None
    e=G00.sqrt()
    f=G01/e
    A=times(1/(m*(1-s)),[u,v-2*u])
    W=times(1/(I(m*(m-1)).sqrt()*(1-s)),[e,f-2*e])
    if log is not None:log.append(('mix',k,s))
    return rank(m,h,tstar,I(z),A,W,log)


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    a=sys.argv
    if a[1]=='core':
        d,n,m=map(int,a[2:5])
        h=choose(d,n)
        log=[]
        result=rotate(d,n,h,m,F(a[5]),F(a[6]) if len(a)>6 else F(1),log)
        print('result',result)
        for row in log:print(row)
    if a[1]=='thin':
        d,n,m=map(int,a[2:5])
        h=choose(d,n)
        log=[]
        z=F(a[5])
        result=thin(d,n,h,m,z,int(a[6]),log)
        g=Geometry(d,n,X_interval(d,h,F(1,n)))
        print('result',d,n,h,result,g.certify(z))
        for row in log:print(row)
