"""Check two-size algebra independently from the scaled interval proof.

Fractions check the obstruction identically on a test family. Decimal is only
a diagnostic on the root, mixture, and mixed-point equations. The continuous
domain proof uses guard_sizes.py, not the finite evaluations here.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product


def obstacle(h,l,w):
    j=h-1
    c=sum(p/(a+1)for p,a in zip(w,l))
    K=1/sum(p*a/(a-1)for p,a in zip(w,l))
    P=K*h*(1-c)
    V2=P*P-j*(2*P-K*h)
    G=P+V2*(1-c)/(c*P)
    r=1/K-1;J=1/c-1;Y=G/K
    assert J+j-j*(J-1)*r==Y
    assert 0<Y<=J<=l[1] and r*(J-1)>1 and 1/r>j
    assert Y-1/(1-K)==(r*(J-1)-1)*(1/r-j)>0
    assert Y-(1-K)*Y*Y<0
    return c,K,P,V2,G


def dec(q):
    return D(q.numerator)/D(q.denominator)


def sample(h,l,w):
    c,K,P,V2,G=map(dec,obstacle(h,l,w))
    w=list(map(dec,w))
    j=h-1
    V=V2.sqrt(); A=V/c
    b=[a-1 for a in l]
    T=[(D(h)*(a+1-h)/a).sqrt()for a in l]
    pi=[w[i]*K*l[i]/b[i]for i in (0,1)]
    def avg(f):
        return pi[0]*f(0)+pi[1]*f(1)
    def eq(a,b):
        assert abs(a-b)<D('1e-48')*(1+abs(a)+abs(b)),(a,b,h,l,w)
    Y=[D(h)*a/(a+2)for a in b]
    Z=[T[i]*b[i]/(b[i]+2)for i in (0,1)]
    r=[y-P for y in Y]
    H=avg(lambda i:Z[i]**2)
    N=[(V*Z[i]-r[i]*Z[1-i])/H for i in (0,1)]
    eq(avg(lambda i:N[i]**2),1)
    eq(avg(lambda i:r[i]),0)
    eq(H,V*V-r[0]*r[1])
    eq((G-2*P)/(A-2*V),(P-j)/V)
    C=-avg(lambda i:b[i]*r[i]*(1-T[i]*N[1-i]))
    chi=V*T[0]*T[1]*Y[0]*Y[1]*(l[1]-l[0])/(h*h)
    chi+=b[0]*T[0]*r[1]*Z[0]-b[1]*T[1]*r[0]*Z[1]-(l[1]-l[0])*H
    eq(C*H,pi[1]*r[1]*chi)
    assert C>0
    ans=[]
    for s in (F(1,1000),F(1,8),F(1,2),F(7,8),F(999,1000),F(1)):
        u=P*dec(s); v=(A-(A*A-4*u*(G-u)).sqrt())/2
        def coords(i,f):
            return u+r[i]*f, N[i]*v+r[i]*N[1-i]*f
        def slack(i,f):
            m,z=coords(i,f)
            return m*(b[i]-m)-z*(b[i]*T[i]-z)
        f0=avg(lambda i:slack(i,D(0)))/C
        eq(avg(lambda i:slack(i,f0)),0)
        assert slack(1,f0)<D('1e-48') and min(coords(i,f0)[1]for i in (0,1))>0
        # Eliminate f and solve the second quadratic for z rather than f.
        a=u-(N[1]/N[0])*v
        t=1/N[0]
        u0=a*(b[1]-a)
        u1=(b[1]-2*a)*t-b[1]*T[1]
        u2=1-t*t
        z=2*u0/((u1*u1-4*u0*u2).sqrt()-u1)
        f=(z-N[1]*v)/(r[1]*N[0])
        eq(slack(1,f),0)
        assert f<=f0+D('1e-48') and slack(0,f)>-D('1e-48')
        m,z=map(list,zip(*(coords(i,f)for i in (0,1))))
        for i in (0,1):
            assert 0<m[i]<b[i] and 0<z[i]<b[i]*T[i]/2
            if s==1:eq(m[i],Y[i]);eq(z[i],Z[i])
        assert m[1]<=Y[1]+D('1e-48')
        eq(sum(w[i]*l[i]*m[i]/b[i] for i in (0,1)),u/K)
        ans.append((u,v,m,z))
    for (u,v,m,z),(p,q,y,x)in product(ans,repeat=2):
        eq(sum(w[i]*l[i]*(m[i]*y[i]-z[i]*x[i])/b[i] for i in (0,1)),(u*p-v*q)/K)
    return len(ans)**2


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    groups=checks=0
    with localcontext()as ctx:
        ctx.prec=94
        for h in [3,4,5,8,19,65,186,500,20000]:
            for s in (-1,0,1):
                for p in [F(1,10000),F(17,83),F(1,2),F(9999,10000)]:
                    checks+=sample(h,[2*h-2,2*h+s],[p,1-p])
                    groups+=1
    print('PASS rational endpoint obstructions',groups,
          'diagnostic decimal root and mixed-pair checks',checks,flush=True)


if __name__=='__main__':tests()
