"""Extra t=T/N restrictions from the equal-tail variance polynomial."""
from bisect import bisect_right
from functools import lru_cache
from math import comb
from anchor_rational import F,root,sqrt,lo,hi
from review_band7 import branch,zmax


def slopes(a,h,x,z):
    E=branch(a,h,x)
    y=F('.63')-F('.58')*a+x*(F('.121')-a/5)/(1-(F('.86')-F('1.6')*a)*x)
    y=F((1000*y+F(1,2))//1,1000)
    l,r=y-h*h/2,y+h*h/2
    assert F('.53')<=l<=r<=F('.75') and 0<=x<=z<=zmax
    dl=1+a**3-2*h*r
    du=min(F(1),1+h**3-2*a*l)
    wl=(1-h*r)*(1-r*z)
    wu=(1-a*l)*(1-l*x)+r*du*z*z*h*h/4
    rad=sqrt(r*du*wu)
    ds=1-r*z-z*z*h*du/2
    vs=1-h*r-r*du*z*h*h/2
    assert min(dl,wl,ds,vs,2*l-3*h*h)>0
    da=l*((2*l-3*h*h)*wl+dl*l*ds)
    ma=lo((1-r*z*du/2-2*h*E+da/(2*rad))/(r-a*a))
    mz=lo(l*dl*(l*vs/rad-h)/(2*(r-a*a)))
    assert ma>0 and mz>0 and E-ma*(2*h-a)-mz*(z-x)>0
    return E,ma,mz


def bernstein(c,l,r):
    """Degree-four Bernstein coefficients on [l,r], via endpoint derivatives."""
    p0,p1,p2,p3,p4=c
    def value(t):
        return p0+t*(p1+t*(p2+t*(p3+t*p4)))
    def derivative(t):
        return p1+t*(2*p2+t*(3*p3+t*4*p4))
    k0=value(l)
    k1=k0+derivative(l)*(r-l)/4
    k4=value(r)
    k3=k4-derivative(r)*(r-l)/4
    k2=(16*value((l+r)/2)-k0-4*k1-4*k3-k4)/6
    return k0,k1,k2,k3,k4


def polynomials(a,h,x,z,beta):
    E,ma,mz=slopes(a,h,x,z)
    u=1-beta
    for j in (x,z):
        b=1-h*(E-ma*(h-a)-mz*(j-x))
        for k in (a,h):
            e=E-ma*(k-a)-mz*(j-x)
            den=(1,-4*k,4*k*k,0,0)
            num=(0,b,-b*(4*k+j)-e*e,4*b*k*(k+j)+2*e*u,-4*b*j*k*k-u*u)
            yield num,den,b,e,k,j


class Tail:
    """Lower polynomial envelope on a fixed rational mesh, queried by V_eq cap."""
    def __init__(self,R,end,x,z,beta,t0,t1,bins=192):
        a,h=1/end,1/R
        assert t0<t1 and 0<2*h*t1<1
        self.grid=[t0+(t1-t0)*i/bins for i in range(bins+1)]
        polys=list(polynomials(a,h,x,z,beta))
        vals=[]
        for i,(l,r) in enumerate(zip(self.grid,self.grid[1:])):
            lower=F(10**6)
            for num,den,b,e,k,j in polys:
                n=bernstein(num,l,r)
                d=bernstein(den,l,r)
                assert min(d)>0
                lower=min(lower,*(v/w for v,w in zip(n,d)))
            vals.append((lo(max(F(0),lower)*R**2),i))
        self.key=[]
        self.ranges=[]
        first,last=bins,-1
        for v,i in sorted(vals):
            first,last=min(first,i),max(last,i)
            self.key.append(v)
            self.ranges.append((self.grid[first],self.grid[last+1]))

    def extent(self,upper):
        i=bisect_right(self.key,upper)
        return self.ranges[i-1] if i else None

    def adjusted(self,g,initial):
        def slices(B0,B1,y0):
            R,end=g.chiN
            bounds=self.extent(g.quarter-g.defect+B1)
            if bounds is None:
                g.feed=[]
                return lambda *args:0
            tm,tu=g.tmin,g.tup
            g.tmin=max(tm,bounds[0]/end)
            g.tup=min(tu,bounds[1]*end**2)
            try:
                base=initial(B0,B1,y0)
            finally:
                g.tmin,g.tup=tm,tu
            def test(A,r,rmin,need):
                limit=self.extent(g.quarter-g.defect+B1*(1-2*rmin))
                if limit is None:return 0
                pos=len(g.feed)
                answer=base(A,r,rmin,need)
                if not answer:return 0
                fresh=[]
                for row in g.feed[pos:]:
                    l=max(row[0],limit[0])
                    h=min(row[1],limit[1])
                    if l<=h:fresh.append((l,h)+row[2:])
                g.feed[pos:]=fresh
                return max((v[-1] for v in fresh),default=0)
            return test
        return slices


def check():
    from random import Random
    rng=Random(1531)
    old=total=0
    for d in range(343,512):
        root0=F(7)
        root1=F(8)
        for _ in range(32):
            mid=(root0+root1)/2
            if mid**3>d:root1=mid
            else:root0=mid
        for trial in range(3):
            R=max(F(7),root0-F(rng.randrange(100),1000))
            end=min(F(8),root1+F(rng.randrange(100),1000))
            a,h=1/end,1/R
            x=F(rng.randrange(700,781),1000)
            z=x+F(rng.randrange(1,41),1000)
            q=x+(z-x)*F(rng.randrange(101),100)
            alpha=a+(h-a)*F(rng.randrange(101),100)
            E,ma,mz=slopes(a,h,x,z)
            y=F('.63')-F('.58')*a+x*(F('.121')-a/5)/(1-(F('.86')-F('1.6')*a)*x)
            y=F((1000*y+F(1,2))//1,1000)
            v=y+F(rng.randrange(-100,101),200)*h*h
            D=1-2*alpha*v+alpha**3
            rad=v*D*((1-alpha*v)*(1-v*q)+v*D*q*q*alpha**2/4)
            e=E-ma*(alpha-a)-mz*(q-x)
            side=e*(v-alpha*alpha)-v*v+alpha-v*q*alpha*D/2
            assert side>=0 and side*side>=rad
            beta=z*h*h
            t=F(rng.randrange(50,100),100)
            l=t-F(1,50)
            r=t+F(1,40)
            b=1-alpha*e
            u=1-b*q*alpha*alpha
            assert e-u*t>0
            actual=b*t*(1-q*t)-t*t*((e-u*t)/(1-2*alpha*t))**2
            bound=F(100)
            for num,den,b0,e0,k,j in polynomials(a,h,x,z,beta):
                n=bernstein(num,l,r)
                w=bernstein(den,l,r)
                ix=(t-l)/(r-l)
                def interp(coeffs):
                    return sum(c*comb(4,i)*ix**i*(1-ix)**(4-i) for i,c in enumerate(coeffs))
                assert interp(w)==(1-2*k*t)**2
                assert interp(n)==b0*t*(1-j*t)*(1-2*k*t)**2-t*t*(e0-(1-beta)*t)**2
                bound=min(bound,*(a0/b1 for a0,b1 in zip(n,w)))
                total+=1
            assert bound<=actual
            old+=1
    print('PASS joint branch upper bound and equal-profile polynomial',old,total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    check()
