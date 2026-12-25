"""Rational regression of the auxiliary envelope on the R7 lower rectangles.

The exact identities checked here accompany the analytic slope argument.
The finite rational grid is diagnostic only.
"""
from fractions import Fraction as F
from math import comb
from sys import argv
import os
from review_r7_cont_bottom import lower


def check():
    from review_band7_geometry import F as R,slopes,bernstein,polynomials
    count=identities=sectors=0
    for key,spec in lower().items():
        if key=='cl0':continue
        lo,hi,x,z=map(R,spec[:4])
        a,h=1/hi,1/lo
        E,ma,mz=slopes(a,h,x,z)
        y=R('.63')-R('.58')*a+x*(R('.121')-a/5)/(1-(R('.86')-R('1.6')*a)*x)
        y=R((1000*y+R(1,2))//1,1000)
        for i in range(7):
            alpha=a+(h-a)*i/6
            for j in range(7):
                s=x+(z-x)*j/6
                e=E-ma*(alpha-a)-mz*(s-x)
                assert 0<1-h*(E-ma*(h-a)-mz*(s-x))<=1-alpha*e
                for k in range(11):
                    v=y+h*h*(k-5)/10
                    D=1-2*v*alpha+alpha**3
                    W=(1-alpha*v)*(1-s*v)+v*D*s*s*alpha*alpha/4
                    side=e*(v-alpha**2)-v*v+alpha-v*s*alpha*D/2
                    assert side>0 and side**2>=v*D*W>0
                    count+=1
        for beta in (R(0),z/lo**2):
            for num,den,b,e,k,s in polynomials(a,h,x,z,beta):
                for i in range(7):
                    l=R(4+i,10)
                    r=l+R(1,10)
                    c=bernstein(num,l,r)
                    d=bernstein(den,l,r)
                    assert min(d)>0
                    for j in range(5):
                        w=R(j,4)
                        t=l+(r-l)*w
                        weights=[comb(4,i)*w**i*(1-w)**(4-i) for i in range(5)]
                        def evaluate(values):
                            return sum(v*u for v,u in zip(values,weights,strict=True))
                        assert evaluate(d)==(1-2*k*t)**2
                        assert evaluate(c)==b*t*(1-s*t)*(1-2*k*t)**2-t*t*(e-(1-beta)*t)**2
                    identities+=1
        sectors+=1
    assert (sectors,count,identities)==(22,11858,1232)
    print('PASS R7 tail interpolation',R.__name__,'regions',sectors,
          'branch samples',count,'Bernstein pairs',identities)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:]==['fraction']:os.environ['COLT_FRACTION']='1'
    else:assert len(argv)==1
    check()
