"""Independent rational check of the two-column covariance change."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product


def audit(d,n,k,radius,tilt,stats):
    b=Q(d+1-n,d)
    beta=b/n
    kap=2*b-1-beta
    eta=1-b
    mean=Q(2*n,3*d)
    v=[mean-radius,mean,mean+radius]
    cnt=[1,d-3,2]
    labels=range(3)
    def dot(w):
        return sum(cnt[i]*w(i) for i in labels)
    T=dot(lambda i:v[i])
    p=[u/T for u in v]
    g=[eta-kap*u/(1-2*u) for u in v]
    G=dot(lambda i:p[i]*g[i])
    h=[G-u for u in g]
    c=dot(lambda i:p[i]*h[i]/(1-2*p[i]))/(1+dot(lambda i:p[i]/(1-2*p[i])))
    f=[(h[i]-c)/(1-2*p[i]) for i in labels]
    assert kap*T>=2*(eta-G+c) and f==sorted(f)
    r=[(h[i]+tilt*(f[i]-c))/(1-beta-2*G+2*tilt*c) for i in labels]
    assert r==sorted(r) and dot(lambda i:p[i]*r[i])==0
    if min(r)<=Q(-1,2):return
    y=[p[i]*(1+r[i]) for i in labels]
    z=[u/(1+u) for u in r]
    m=[k*u for u in p]
    rho=[k*y[i]*(1-z[i]**2) for i in labels]
    assert rho==[m[i]*(1+z[i]) for i in labels]
    assert max(m)<Q(1,2) and rho==sorted(rho)
    B=dot(lambda i:y[i]*rho[i])
    L=1-B/k
    D=[k*y[i]*(1-rho[i])/L for i in labels]
    Z=[z[i]/(1-rho[i]) for i in labels]
    Y=[1/(1-rho[i])-1/(1-B) for i in labels]
    assert dot(lambda i:D[i]*Z[i])==dot(lambda i:D[i]*Y[i])==0
    a=(k-1)*L/k
    bb=(k-1)*(1-B)/(k*k)
    q=bb/a
    assert q==(1-B)/(k-B)
    ez=a*dot(lambda i:D[i]*Z[i]**2)
    ey=bb*dot(lambda i:D[i]*Y[i]**2)
    cross=dot(lambda i:D[i]*Z[i]*Y[i])
    assert cross==k*dot(lambda i:p[i]*r[i]*Y[i])/L>=0
    rl,rh=min(rho),max(rho)
    assert ey<=(rh-B)*(B-rl)/((1-rl)*(1-rh))
    stats['profiles']+=1
    for t in (Q(1,16),Q(1,8),Q(1,4),Q(3,8),Q(1,2)):
        den=1-q*t*t
        u=[Z[i]-q*t*Y[i] for i in labels]
        w=[Y[i]-t*Z[i] for i in labels]
        assert dot(lambda i:D[i]*u[i])==dot(lambda i:D[i]*w[i])==0
        assert a*dot(lambda i:D[i]*u[i]**2)<=ez+q*t*t*ey
        for i,j in product(labels,repeat=2):
            assert (a*u[i]*u[j]-bb*w[i]*w[j])==den*(a*Z[i]*Z[j]-bb*Y[i]*Y[j])
            stats['matrix entries']+=1
        # Test each coordinate against a deliberately larger rational box.
        bl,bh=max(rl,B-Q(1,200)),min(rh,B+Q(1,160))
        ql,qh=(1-bh)/(k-bh),(1-bl)/(k-bl)
        for i in labels:
            zl,zh=z[i]-Q(1,150),z[i]+Q(1,130)
            ml,mh=m[i]*Q(19,20),m[i]*Q(21,20)
            assert mh<Q(1,2) and -1<zl and zh<1
            l,h=zl-t*qh,zh-t*ql
            left=l/(1-(mh if l<0 else ml)*(1+zl))+t/(k-bl)
            right=h/(1-(mh if h>0 else ml)*(1+zh))+t/(k-bh)
            assert left<=u[i]<=right
            yl=min((1-t*v)/(1-ml*(1+v)) for v in (zl,zh))
            yh=max((1-t*v)/(1-mh*(1+v)) for v in (zl,zh))
            assert yl<=w[i]+1/(1-B)<=yh
            stats['coordinate bounds']+=1
        stats['transforms']+=1


def main():
    stats=Counter()
    for d,n in [(74,20),(79,21),(84,22),(94,24),(100,25),(116,28)]:
        for h,r,t in product((-1,1),(Q(1,25),Q(1,16),Q(1,12)),(0,Q(1,2),1,Q(9,5),Q(5,2))):
            audit(d,n,(2*n)//3+h,r,t,stats)
    print('PASS',dict(stats))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
