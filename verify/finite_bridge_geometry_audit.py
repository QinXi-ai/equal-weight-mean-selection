"""Independent algebra and rational substitution checks for the anchor test."""
from csv import DictReader
from fractions import Fraction as F
from pathlib import Path
from random import Random
import finite_bridge_geometry as guard


def moments():
    # No inequality is inferred from random tests. These substitutions
    # check the identities from which the inequalities in the note follow.
    gen=Random(81345)
    checks=0
    for k in range(15):
        for j in range(20):
            for den in range(1,24):
                h=F(j*5,den)
                assert 2*min(k,h)>=2*k-k*(k-1)-2*k*max(0,1-h)
                checks+=1
    print('PASS pointwise min inequalities',checks)
    for _ in range(2000):
        n=gen.randrange(10,200)
        b=F(gen.randrange(600,990),1000)
        k=2*b-1-b/n
        x,y=(F(gen.randrange(1,498),1000) for _ in range(2))
        e,f=(F(gen.randrange(1,200),1000) for _ in range(2))
        p,q=b*x+e,b*y+f
        R,S=k*x*x-(1-2*x)*e,k*y*y-(1-2*y)*f
        cross=(x*q+y*p-x*y-b*x*y/n)
        diff=p+R+q+S-2*cross-b*(x+y)
        assert diff==(x-y)*(k*(x-y)+2*(e-f))
        A=F(gen.randrange(1,n*3),3)
        s=F(gen.randrange(-50,50),100)
        u=F(gen.randrange(1,100),150)
        P=A*(1+s)
        raw=x*P+A*p-x*A-b*x*A/n
        cov=raw-p*P
        R0=P-b*A
        var=b*A*(1-A/n)-(P-A)**2
        r=P+u*A
        # This is exactly the expression before the absolute-value
        # Cauchy bound, including e and both exchange weights.
        left=r*(2*p-R-e)-R0-(r*p-raw)
        L=2*p-e-R-1+b-b*x/n
        C=1-(1+b)*x+R
        w=b*x-R
        assert left/A==L-C*s+u*w
        assert var/A**2==b*(1/A-F(1,n))-s*s
        assert C+w==1-x
        Q=C*C+p+R-w*w
        assert Q==(1-x)**2-(1-2*x)*b*x+(3-2*x)*R+e
        inv=1/b
        h=2-F(1,n)
        E=e/k
        assert L/b==h*x-(h-inv)*x*x+2*(1-x)*(h-inv)*E+1-inv
        assert Q/b==((1-x)**2*inv-(1-2*x)*x+(3-2*x)*(h-inv)*x*x
                     +(1-(3-2*x)*(1-2*x))*(h-inv)*E)
        d=gen.randrange(n,3*n)
        # Aggregate one x, one y and the remaining d-2 labels equal to v.
        v=F(gen.randrange(1,498),1000)
        t=F(gen.randrange(1,200),1000)
        T=x+y+(d-2)*v
        pair=diff+(d-2)*(x-v)*(k*(x-v)+2*(e-t))
        excess=k*(y*(x-y)+(d-2)*v*(x-v))+2*((x-y)*f+(d-2)*(x-v)*t)
        assert (pair-(d-n+1)*R==
                (d-n+1+2*x*(n-1)-2*T)*e-k*x*(T-(n-1)*x)-excess)
    print('PASS exchange, exact mean, factorial, cross and aggregate identities',2000)


def level():
    gen=Random(311702)
    ncheck=0
    for _ in range(300):
        theta=F(gen.randrange(10,331),1000)
        u=F(gen.randrange(700,1000),1000)
        eta=u*theta
        k=u-2*eta
        sigma=F(gen.randrange(3,110),500)
        tau=(eta+sigma)/(u+2*sigma)
        M=tau+F(gen.randrange(1,50),100)
        t=F(gen.randrange(1,90),100)*tau
        z=t/(M-t)
        H=1+(1-2*M)*z
        g=(eta-u*t)/(1-2*t)
        assert g==eta-k*M*z/H
        dg=-k*M/H**2
        d2g=2*k*M*(1-2*M)/H**3
        dY=g+sigma+z*dg
        d2Y=2*dg+z*d2g
        assert d2Y==-2*k*M/H**3
        assert d2g*dY-dg*d2Y==2*k*M*(u+2*sigma)*(tau-M)/H**3
        ncheck+=1
    print('PASS derivatives of the water-level envelope',ncheck)


def quartic(path):
    # Capture the five integer coefficients produced by the checker.
    # Sample/evaluate at five independent rational points against the
    # original unscaled inequality, allowing one common positive factor.
    g=guard
    old_poly=g.polynomial
    old_sign=g.positive
    stats=[0,0]
    def test(b,n,theta,t0,t1,N,A,C):
        if t0>=t1:return True
        seq=[]
        def inspect(q,depth=13):
            if not seq:seq.append(q)
            return old_sign(q,depth)
        g.positive=inspect
        try:result=old_poly(b,n,theta,t0,t1,N,A,C)
        finally:g.positive=old_sign
        assert len(seq)==1
        poly=seq[0]
        B=F(b,g.S)
        J=1-1/(2*n*B-1)**2
        ratio=None
        for r in (F(0),F(1,9),F(1,2),F(1),F(6)):
            x=(t0+r*t1)/(1+r)
            v=(1-B/n)*(theta-x)/(1-2*x)
            sig=N*x*v/(A-C*x)
            f=(B*J*(B-n*v*sig)-(1-B+sig)**2)
            if result:assert f>=0
            raw=(1+r)**4*(1-2*x)**2*(A-C*x)**2*f
            scaled=sum(c*r**i for i,c in enumerate(poly))
            if raw:
                if ratio is None:ratio=scaled/raw
                assert ratio>0 and ratio*raw==scaled
            else:
                assert scaled==0
            stats[1]+=1
        stats[0]+=1
        return result
    idx=g.candidates()
    with Path(path).open(encoding='ascii') as f:
        data=list(DictReader(f))
    for row in data:
        d,n,h=(int(row[k]) for k in ('d','n','h'))
        point=d+1-n
        # The quadratic is decreasing there and nonnegative, hence the
        # regular-simplex value is to the left of the smaller root.
        c=h*(2*(d-h)*n-(d-2*h+1))
        assert 2*(h-1)*n*point<=c
        assert n*(h-1)*point**2-c*point+n*h*(d-h)*(d-h+1)>=0
    print('PASS comparison at regular-simplex branch',len(data))
    g.polynomial=test
    try:
        for row in data[::max(1,len(data)//64)]:
            d,n,h=(int(row[k]) for k in ('d','n','h'))
            assert g.cell(d,n,h,idx)[0]==row['method']
    finally:g.polynomial=old_poly
    print('PASS unscaled quartics',stats[0],'independent rational evaluations',stats[1])


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    moments()
    level()
    quartic(sys.argv[1] if len(sys.argv)>1 else 'finite_bridge_anchor_cells.csv')
