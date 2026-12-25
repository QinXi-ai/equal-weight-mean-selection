"""Rational validation of the trace cut in the inverse-direction test."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from universal_geom_rotate import TraceShape


def bound(m,k):
    return min(Q(k),Q(k*(m-k),m)+1,
               Q(k*(m-k),m)+Q(1,2)+Q(k,m-k))


def audit(stats):
    for m in (40,52,68,76,92,100,116,144,164):
        for k in range(5,min(30,m//2)):
            shape=object.__new__(TraceShape)
            shape.d=m
            cap=bound(m,k)
            assert k*shape.kernel_factor(k,k)==cap
            stats['size checks']+=1
            stats['strict cuts']+=int(cap<k)
            for deleted in (0,1,m//10):
                p_count=m-deleted
                for ones in range(min(deleted,k-1)+1):
                    q=k-ones
                    if not 1<=q<p_count:continue
                    # The retained number of either outcome cannot grow.
                    assert Q(q*(p_count-q),p_count)<=Q(k*(m-k),m)
                    stats['deletions']+=1
            # Two orthogonal, balanced sign directions. The eigenvalues
            # are 1-a and 1+b on the two directions, 1 on the others.
            p=Q(k,m)
            for a,b in product((Q(0),Q(1,9),Q(2,5)),(Q(0),Q(1,50))):
                D=p*(1-p)*m/(m-1-a+b)
                T=m*D
                j=a/(T*(1-a))
                f=4*b/(T*(1+b))
                assert D<min(p,1-p) and D<=Q(1,2)
                assert 1/(1+j*T)==1-a and 1/(1-f*T/4)==1+b
                trpos=1+j*T/(1+j*T)
                trneg=f*T/(4-f*T)
                assert trpos<2 and trneg>=0
                # Compute one diagonal and each kind of off-diagonal.
                v=lambda i,z,h:D*(i-Q(1,m)-a*z/m+b*h/m)
                assert v(1,1,1)==p*(1-p)
                assert sum(v(0,z,h)*(m//4) for z,h in product((-1,1),repeat=2))+D==0
                assert T-m*p*(1-p)==D*(trpos-trneg)<1
                assert T<k-Q(k*k,m)*(1-1/T)+Q(1,2)
                assert T<cap
                stats['two directions']+=1


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    stats=Counter()
    audit(stats)
    print('PASS',dict(stats))
