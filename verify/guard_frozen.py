"""Outward dyadic tests for the high end of the normalized core law.

No numerical solver or floating comparison. See FROZEN_ZH.md.
"""
from collections import Counter
from fractions import Fraction as F
from outward import I, UNIT
from guard_sizes import uniform


def high(e,x,t,m,cut):
    # L=2h+e, x=1/L, t=L-J. D=(L+1)^2/(4L)-A^2, H=L*(1-G).
    D=(1-e*e)*x/4+(1-e*e*x**2)*(2-t*x)*t/(4*(1-x))
    H=t*(1+e*x)/(2*(1-x))
    G=1-x*H
    ax=(1+x)**2/4-x*D
    if not ax>2*x or not G>m or not cut*x<F(1,2):return False
    # A*a_i <= 3/10 since A^2 > 2 and G <=1.
    B=2*H*(ax-x*F(3,10))/(G-m)
    return (1-x)*((I(F(2,5)))**2+(I(F(1,2))-m)**2)+B>D


def boxes(e,h,cut,limit=32):
    upper=I(F(1,2*h+e))
    todo=[((I.raw(0,upper.hi),I.raw(0,UNIT),I.raw(0,UNIT//2)),0)]
    count=Counter()
    while todo:
        v,d=todo.pop()
        if high(e,*v,cut):
            count[d]+=1
            continue
        if d>=limit:raise ArithmeticError((e,h,cut,v))
        widths=[a.hi-a.lo for a in v]
        weights=(widths[0]*(2*h+e),widths[1]*2,widths[2]*2)
        j=max(range(3),key=weights.__getitem__)
        a=v[j]
        mid=(a.lo+a.hi)//2
        for part in I.raw(a.lo,mid),I.raw(mid,a.hi):
            todo.append((v[:j]+(part,)+v[j+1:],d+1))
    print('PASS high core e',e,'h>=',h,'cut',cut,'boxes',sum(count.values()),
          'max depth',max(count),flush=True)
    return sum(count.values())


def tests():
    if not __debug__:raise RuntimeError('Use normal Python')
    for e,h,cut in ((-1,10,F(3,2)),(0,10,F(5,2))):
        print('checking e',e,'h>=',h,'cut',cut,flush=True)
        uniform(e,I(F(1,h)).sqrt(),25,cut)
        boxes(e,25,cut)


if __name__=='__main__':tests()
