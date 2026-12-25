"""Check interval scores against the original rational linear edge data."""
from fractions import Fraction as F
from random import Random
from universal_geom_edge import CASES, ratios, ratio


def direct(k,x,r,lo,hi):
    # Compute a, b, both directions and their centered energy from scratch.
    m=len(x)
    ix=range(m)
    assert sum(x)==1 and sum(x[i]*r[i] for i in ix)==0
    M=k*max(x)
    R=max(map(abs,r))
    E=(k-1)*sum(x[i]*r[i]**2 for i in ix)
    values=ratios(lo,M,R,E,hi)
    if not values:
        return 0,0
    y=[x[i]*(1+r[i]) for i in ix]
    z=[r[i]/(1+r[i]) for i in ix]
    rho=[k*y[i]*(1-z[i]**2) for i in ix]
    B=sum(y[i]*rho[i] for i in ix)
    L=1-B/k
    D=[k*y[i]*(1-rho[i])/L for i in ix]
    T=sum(D)
    Z=[z[i]/(1-rho[i]) for i in ix]
    Y=[1/(1-rho[i])-1/(1-B) for i in ix]
    assert sum(D[i]*Z[i] for i in ix)==sum(D[i]*Y[i] for i in ix)==0
    assert max(D)<=F(1,2)
    a=(k-1)*L/k
    b=(k-1)*(1-B)/(k*k)
    EZ=a*sum(D[i]*Z[i]**2 for i in ix)
    EY=b*sum(D[i]*Y[i]**2 for i in ix)
    h=sum(D[i]*Z[i]*Y[i] for i in ix)
    bp=b/(1+EY)
    delta=1-EZ+a*bp*h*h
    assert delta>0
    Zp=[Z[i]-bp*h*Y[i] for i in ix]
    mid=R/2*(1/(1-M+(1-2*M)*R)-1/(1-M-(1-2*M)*R))
    radius=a*max((z-mid)**2 for z in Zp)/delta
    ell=a*mid**2/delta
    sigma=a*sum(D[i]*Zp[i]**2 for i in ix)/delta
    dy=bp*(max(Y)-min(Y))**2
    for name,(pos,neg) in values.items():
        a0,b0,c0,p0,cap,K0,T0=CASES[name]
        assert T>T0
        gap=pos-a0*radius-c0*ell-p0*sigma/T
        assert gap>=0 and T**5*gap**4>=(b0*radius)**4
        assert neg*cap*(1-T0/T)>=dy*max(K0,k)
    return len(values),int(3*max(rho)>1)


def run():
    rng=Random(12242026)
    count=checked=large=0
    for k in (8,9,10,11,14,21,29,43):
        for repeat in range(9):
            m=k*(3+repeat%4)
            weights=[rng.randrange(85,104) for _ in range(m)]
            x=[F(t,sum(weights)) for t in weights]
            raw=[F(rng.randrange(-9,10),70+4*repeat) for _ in range(m)]
            mean=sum(x[i]*raw[i] for i in range(m))
            r=[v-mean for v in raw]
            for lo,hi in ((F(k),F(k)),(k-F(5,4),k+F(7,3)),(F(k),None)):
                rows,high=direct(k,x,r,lo,hi)
                count+=bool(rows)
                checked+=rows
                large+=high
    assert count>=200 and large>=20
    print('matrices and budget intervals',count,'comparisons',checked,
          'cases above one-third rho',large)
    h=ratios(10,F('.25'),F('.33'),F('.25'),15)
    j=ratios(16,F('.25'),F('.33'),F('.25'))
    assert max(min(map(max,h.values())),min(map(max,j.values())))==ratio(
        10,F('.25'),F('.33'),F('.25'))<1
    print('PASS')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    run()
