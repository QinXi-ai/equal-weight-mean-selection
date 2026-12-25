"""Rational checks for the three-profile slice with a singleton middle label."""
from fractions import Fraction as F
from itertools import product
from random import Random

from universal_geom_overlap import check_slice


def ctr(x,i,j):
    return x[i]*(F(i==j)-x[j])


def bilinear(x,y,i,j):
    return (x[i]-y[i])*(x[j]-y[j])


def check_mapping(r,t,l,mu,s):
    T = r+t+l
    nu = (r*mu+l*s)/t
    assert -nu <= s <= mu and T*mu*nu < 1
    b,c,d = r*t*(1/T-mu*nu),r*l*(1/T+mu*s),t*l*(1/T-nu*s)
    assert c+d == l-l*l*(1/T+s*s)
    R0,S0 = b*c/d,b*d/c
    R,S = r-b-c,t-b-d
    assert R-R0 == r*r*(mu+nu)*(mu-s)/(1-T*nu*s) >= 0
    assert S-S0 == t*t*(mu+nu)*(s+nu)/(1+T*mu*s) >= 0
    r0,t0,u0 = b+c+R0,b+d+S0,c+d+c*d/b
    assert min(r0,t0) >= F(1,2)
    A2 = r0+t0+u0
    assert r0*r0 == A2*R0 and t0*t0 == A2*S0 and r0*t0 == A2*b
    assert u0-l == l*l*(mu-s)*(s+nu)/(1-T*mu*nu) >= 0
    assert c+d <= F(1,4) and u0 <= F(1,3)
    M,m = max(mu,nu),min(mu,nu)
    y = max(m,M/(1+2*T*M*M))
    old = T*M*m*(1-T*M*m)/(M+m)**2
    new = T*M*y*(1-T*M*y)/(M+y)**2
    assert new >= old and T*y/(M+y) >= 2*new
    if y > m:
        assert new == 1/(4*(1/T+M*M))
    for singles in (1,3):
        z = [F(i,45) for i in range(10)]+[F(0)]*singles
        w = [F(9-i,45) for i in range(10)]+[F(0)]*singles
        u = [F(0)]*10+[F(1,singles)]*singles
        I = range(len(z))
        D = [r*z[i]+t*w[i]+l*u[i] for i in I]
        a = [r*mu*z[i]-t*nu*w[i]+l*s*u[i] for i in I]
        assert sum(a) == 0 and sum(D) == T
        q = [(r0*z[i]+t0*w[i]+u0*u[i])/A2 for i in I]
        D0 = [r0*z[i]+t0*w[i]+l*u[i] for i in I]
        T0 = sum(D0)
        for i,j in product(I,repeat=2):
            W = (l*ctr(u,i,j)+b*bilinear(z,w,i,j)
                 +c*bilinear(z,u,i,j)+d*bilinear(w,u,i,j))
            V = W+r*ctr(z,i,j)+t*ctr(w,i,j)
            assert V == F(i==j)*D[i]-D[i]*D[j]/T-a[i]*a[j]
            V0 = W+r0*ctr(z,i,j)+t0*ctr(w,i,j)
            assert V0 == A2*ctr(q,i,j)-(u0-l)*ctr(u,i,j)
            assert V0 == (F(i==j)*D0[i]-D0[i]*D0[j]/T0
                          +A2*(u0-l)/T0*bilinear(q,u,i,j))
            if singles == 1:
                assert V0 == A2*ctr(q,i,j)
    return old


def check_subbranch(m,x):
    # m active labels, 4 other labels, one separate coordinate.
    b,c,d = F(3,16),F(1,8),F(1,8)
    y = F(3,2)-x
    r,t = (x*(m-x)-b-c)/(m-1),(y*(4-y)-b-d)/3
    if not (F(1,2)<r<2*(b+c) and t>=F(1,2)):
        return 0
    z = [F(1,m)]*m+[F(0)]*5
    w = [F(0)]*m+[F(1,4)]*4+[F(0)]
    p = [x/m]*m+[y/4]*4+[F(1,2)]
    assert sum(p)==2
    return check_slice(z,w,p,r,t,b,c,d)


def check_overlap(m,q,k):
    b,c,d = F(3,16),F(1,8),F(1,8)
    x = (F(k)-F(1,2))/(2*m)
    W = q*q+(1-q)**2
    r = (m*m*x*(1-x)-(b+c)*W+2*b*q*(1-q))/(m-W)
    if not (F(1,2)<r<=m/2):
        return 0
    z = [q/m]*m+[(1-q)/m]*m+[F(0)]
    w = [(1-q)/m]*m+[q/m]*m+[F(0)]
    p = [x]*(2*m)+[F(1,2)]
    assert sum(p)==k
    return check_slice(z,w,p,r,r,b,c,d)


def check_example():
    r,t,l = F(35,32),F(35,32),F(35,124)
    b,c,d = F(3,16),F(1,8),F(1,8)
    T,M2 = r+t+l,F(304,1225)
    U = T*M2
    assert T == F(1225,496) and U == F(19,31)
    assert T*(1-U)/4 == F(14700,61504) < F(1,4)
    assert b == r*t*(1/T-M2) and c == r*l/T and d == t*l/T
    assert r/5-(r-b-c)/25 == F(3,16)
    assert c+d == F(1,4)
    assert b+c+b*c/d == b+d+b*d/c == F(1,2)
    # Joint law for the group counts.  Conditional on e=1 they sum to 2,
    # and conditional on e=0 they sum to 3.  Draw uniformly in each group.
    groups = [(1,1,1,F(3,8)),(0,2,1,F(1,16)),(2,0,1,F(1,16)),
              (1,2,0,F(1,4)),(2,1,0,F(1,4))]
    assert all(i+j+h == 3 and w>0 for i,j,h,w in groups)
    assert sum(w for _,_,_,w in groups)==1
    assert sum(i*w for i,j,h,w in groups)==F(5,4)
    assert sum(h*w for i,j,h,w in groups)==F(1,2)
    assert sum(i*(i-1)*w for i,j,h,w in groups)/20 == F(1,16)-(r-b-c)/25
    assert sum(i*j*w for i,j,h,w in groups)/25 == F(1,16)-b/25
    assert sum(i*h*w for i,j,h,w in groups)/5 == F(1,8)-c/5


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    check_example()
    print('PASS strict improvement example and independent five-atom count law',flush=True)
    rng = Random(5107)
    samples = []
    while len(samples) < 50:
        r,t = F(rng.randint(100,180),100),F(rng.randint(100,180),100)
        l = F(rng.randint(6,18),100)
        mu,s = F(rng.randint(10,26),100),F(rng.randint(-4,4),100)
        samples.append(check_mapping(r,t,l,mu,s))
    print('PASS three-profile conversions with one and three middle labels',len(samples),flush=True)
    entries = [check_subbranch(m,F(i,100)) for m,i in product(range(2,6),[55,57,59,61])]
    assert sum(entries)>0
    print('PASS R<v1-2bw branch',sum(bool(q) for q in entries),'raw entries',sum(entries),flush=True)
    entries = [check_overlap(m,F(i,10),k) for m,i,k in product([2,3],[3,6,9],[2,3])]
    assert sum(entries)>0
    print('PASS overlapping profiles and singleton',sum(bool(q) for q in entries),
          'raw entries',sum(entries))
