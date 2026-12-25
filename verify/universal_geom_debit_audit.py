"""Exact atom checks for the anchor and integer-exchange comparison."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from universal_geom_rotate import anchor_credit


def atom(n,j,t,s,stats):
    a,w=anchor_credit(j,t,s)
    if not 0<a<n:return
    g=t+s-1
    w=Q(int(w.numerator),int(w.denominator))
    assert min(w-1,w*g*g-a,2*w*g-3)>=0
    stats['parameters']+=1
    u,v=w.numerator,w.denominator
    for k in range(n+1):
        for h in ((k-1,k) if k else (0,)):
            for k0 in range(n-k+1):
                R=k+k0-j-t*h-s*k
                assert (k0-a)*k*(k-1)*v+u*R*(R-1)>=0
                stats['count atoms']+=1
                if k0<a and k>=2:
                    x=a-k0
                    assert -R>=x+g*(k-2)>0
                    stats['active atoms']+=1


def main():
    stats=Counter()
    for n in (20,29,36,44):
        for j in (n//4,n//2,3*n//4):
            for t,s in product((1,2,3,4,6,10,2*j+1),(-1,0,1)):
                atom(n,j,t,s,stats)
    for n in (20,29,36,44):
        d=4*n+2
        u=Q(1,4)
        z=Q(1,5)
        L,U=Q(2*n,3),Q(2*n,3)+Q(1,80)
        for j,t,s in product((n//3,n//2),(3,4,6,8),(-1,0,1)):
            a,w=anchor_credit(j,t,s)
            if not 0<a<n:continue
            w=Q(int(w.numerator),int(w.denominator))
            den=lambda T,x:d-2*T-(n-1-a)*(1-2*x)
            def gain(T,x):
                C=2*(n-j)-1+t-2*(T+(t-1)*x)
                return t*(2*n-2*T-(t+2*j-1)*x)+(s-1)*C-2*s*(s+t-1)*x
            k=min(den(U,z)/w,min(gain(T,x) for T,x in product([L,U],[z,u])))
            if k<=0:continue
            for i in range(1,5):
                T=L+(U-L)*i/5
                x=z+(u-z)*i/5
                e,f=Q(1,20),Q(1,20)+Q(i,500)
                r=Q(3,5)
                for residual in (Q(0),Q(1,400),Q(1,80)):
                    assert gain(T,x)>=k and den(T,x)>=k*w
                    test=residual+r*gain(T,x)*(f-e)
                    demand=f+w*residual/(r*den(T,x))
                    assert test>=r*k*(demand-e)
                    stats['coupled points']+=1
    print('PASS',dict(stats))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
