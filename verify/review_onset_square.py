"""A square-only onset check at real budget c r^2 for each closed r band."""
from fractions import Fraction as F
from sys import argv


def square(R,z):
    c=1/z
    assert R>0 and c*R**2>=10
    L=1-3*c/(2*R)-1/R**3
    B=c/2+F(12,5)/R**2+20*z/R**4
    assert B>0
    return L,L**2-c*B**2


def check(bands):
    for r,s,z in bands:
        left,diff=square(r,z)
        assert r<s and left>0 and diff>0
        print('PASS onset',r,s,z,'L',left,'square gap',diff,
              'gap floor ppm',diff*10**6//1)


def suggest(r,s,n,scale):
    out=[]
    for i in range(n):
        a,b=r+(s-r)*F(i,n),r+(s-r)*F(i+1,n)
        low,high=0,scale
        while high-low>1:
            mid=(low+high)//2
            if min(square(a,F(mid,scale)))>0:high=mid
            else:low=mid
        out.append((a,b,F(high,scale)))
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if len(argv)==1:
        bands=[tuple(map(F,row.split())) for row in (
            '8 8.125 .789','8.125 8.375 .786','8.375 8.625 .780','8.625 9 .775')]
        from review_r8_records import domains
        assert bands==domains()
        check(bands)
    else:
        a,b,n,scale=map(int,argv[1:])
        check(suggest(a,b,n,scale))
