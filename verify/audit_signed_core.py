"""Checks of the signed extension from the unscaled formulas.
Rational differentiation and exact ordered-position sums use fractions only.
The physical checks independently compare dyadic intervals in both scales.
"""
from fractions import Fraction as F
from itertools import product
from random import Random
from outward import I, UNIT
from guard_signed_core import check
from audit_frozen import data,hit
from two_sizes import branch


def flow():
    rng=Random(24971)
    count=terms=0
    for h in (5,23,51,127,811):
        for off in (F(0),F(1,4),F(9,5),F(2)):
            J=2*h-off
            j=h-1
            for k in (F(2*h),F(3*h+1,1),F(19*h,3)):
                K=1-1/k
                K0=1-F(1,9*h)
                A2,G=data(h,J,K)
                ad=(A2-h*h*J*J)/(2*A2)
                gd=G-h*J
                R=h*J
                assert gd==-j*(J-1)/K
                # z=f/A, q=f_dot/A. Keep all means fixed in time.
                vals=[]
                for s in (F(1,15),F(1,8),F(2,5),F(3,4),F(9,10),F(1)):
                    t=s*G/A2
                    p=(G-t*A2)/(1-t*t*A2)
                    z=t*p
                    assert 0<=p<=G and 0<=z<F(1,2)
                    assert A2*z*(1-z)==p*(G-p)
                    q=(gd*p/A2-ad*z)/(1-2*z)
                    vals.append((p,z,q))
                for run in range(4):
                    w=[F(0)]*len(vals)
                    res=direct=0
                    for i,(p,z,q) in enumerate(vals):
                        for l,(u,v,r) in enumerate(vals[:i]):
                            m=F(rng.randrange(-23,24),7)
                            direct+=2*m*(-p*u+A2*(z*v-q*v-z*r))
                            w[i]+=m*v
                            w[l]+=m*z
                            res-=2*m*(p-R*z)*(u-R*v)
                            terms+=1
                        for a in (F(1,3*h),F(7,20*h),F(0)):
                            m=F(rng.randrange(-23,24),11)
                            # derivative of [K0 Y+(K0-K)hJ a]p+K A a f
                            direct+=2*m*a*(R*p+A2*(q+(ad-1)*z))
                            w[i]-=m*a
                            terms+=1
                    for (p,z,q),x in zip(vals,w):
                        res-=2*x/(1-2*z)*(p-R*z)**2
                    assert direct==res and type(direct)==F
                    count+=1
    print('PASS mixed derivative quadratics',count,'individual terms',terms)


def permutations():
    n=core=outside=0
    for h,off in product((5,17,51),(F(0),F(2,3),F(1),F(7,6),F(2))):
        J=2*h-off
        L=max(2*h-1,-(-J//1))
        K=1-F(1,L)
        A2,G=data(h,J,K)
        for frac in (F(0),F(1,5),F(6,7)):
            r0=5*h
            k0=r0+frac
            K0=1-1/k0
            A02,G0=data(h,J,K0)
            d=r0+4
            high=[]
            for s in (F(5,11),F(7,9),F(1)):
                # Pick points on the initial conic using a/fixed-scale ratio.
                t=-s/(40*h*h)
                Y=(G0-t*A02)/(1-t*t*A02)
                a=-t*Y
                assert a*(1+a)*A02==Y*(Y-G0)
                ell=(Y+h*J*a)/k0
                m=ell-h*J*a/L
                assert 0<m<1 and ell*(1+frac/(2*(r0-L)))<=1
                seq=[m]*L+[ell]*(r0-L)+[frac*ell]+[F(0)]*(d-r0-1)
                assert sum(seq)==Y
                high.append((Y,a,ell,seq))
            for Y,a,ell,seq in high:
                for Z,b,ell2,seq2 in high:
                    pair=Y*Z-sum(x*y for x,y in zip(seq,seq2))
                    pair-=L*(L-1)*A2*a*b/L**2
                    pair-=2*(r0-L)*ell*ell2*frac*(1-frac)/(2*(r0-L))
                    assert pair==K0*(Y*Z-A02*a*b)
                    n+=1
                for k in sorted({F(L),L+F(2,3),F(3*h),F(r0-1),r0+frac/2,k0}):
                    r=int(k);f=k-r
                    _,Z=data(h,J,1-1/k)
                    u=Z/k
                    seq2=[u]*r+[f*u]+[F(0)]*(d-r-1)
                    pair=Y*Z-sum(x*y for x,y in zip(seq,seq2))
                    if r==r0:
                        pair-=2*(r-L)*ell*u*(min(f,frac)-f*frac)/(2*(r-L))
                    assert pair==(K0*Y+(1/k-1/k0)*h*J*a)*Z
                    outside+=1
                for s in (F(0),F(1,7),F(2,3),F(1)):
                    t=s*G/A2
                    p=(G-t*A2)/(1-t*t*A2)
                    z=t*p
                    pair=Y*p-sum(seq[:L])*p/L+L*(L-1)*A2*a*z/L**2
                    assert pair==(K0*Y+(K0-K)*h*J*a)*p+K*A2*a*z
                    core+=1
    print('PASS high pairs',n,'frozen pairs',outside,'free pairs',core)


def physical(d,n,h):
    q=F(1,n)
    A,c,tstar=branch(d,h,q)
    J=1/c-1
    assert J>2*h-2 and J<2*h
    e=-1 if J<2*h-1 else 0
    L=2*h+e
    assert J<L and J>L-1 and L>=100
    b=A/d
    beta=b*q
    u=1-beta
    G=d*(1+beta-b)
    k0=d*(1+beta)/(1+d*beta)
    K0=1-1/k0
    a2,g=data(h,J,K0)
    hit(a2,A**2)
    hit(g,G)
    assert k0>=L and k0<=n and (k0*3>=16*h or 8*n**3>=343*d*d)
    theta=(1-b)/u
    w=theta/(1+((1-2*theta)*(1-d*theta/n)).sqrt())
    T=2*w*(1-w)
    sigma=(u*T-(1-b))/(1-2*T)
    loss=(u+2*sigma)*((1-(1-2*T).sqrt())/2)**2
    hit(d*loss,n*sigma)
    assert T>G/(A+G) and sigma>beta and (d+1)*T<n
    assert n-d*theta>2*n*theta
    P=d*(b*T+(2*b-1-beta)*T*T/(1-2*T))
    a=(P-d*(1+beta)*T)/A
    ell=(P+h*J*a)/k0
    m=ell-h*J*a/L
    A2L,GL=data(h,J,F(L-1,L))
    B2=A2L/L**2
    g=GL/L
    assert G/k0>1-g and g>1-m and B2*a<(1-m)*(g+m-1)
    assert ell*(1+1/(2*(k0-1-L)))<1
    x=I(F(1,h)).sqrt()
    z=h/k0
    info={}
    result=check(e,x,z,L-J,info)
    assert result is None and 'front' in info
    for key,y in dict(A=x**3*A,G=x**2*G,d=x**3*d,W=x**3*(A+G),b=b,beta=beta,
                      theta=theta/x,D=d*x/n,w=w/x,V=T/x,xi=a/(x*x*z),C=(1-g)/x**2,
                      B2=x**2*B2,front=m/z,post=ell).items():
        hit(y,info[key])
    print('PASS original units',d,n,h,'J',J,'k0',k0,'T',T,'gap',(1-m)*(g+m-1)-B2*a)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use normal Python')
    flow()
    permutations()
    for row in ((1000,500,60),(2000,794,97),(5000,1462,182),(10000,2321,292),(100000,10772,1390)):
        physical(*row)
