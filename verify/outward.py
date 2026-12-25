"""Tiny outward dyadic intervals for scalar certificates. Standard library only."""
from fractions import Fraction
from math import isqrt

BITS=192
UNIT=1<<BITS


class I:
    __slots__=('lo','hi')

    @classmethod
    def raw(cls,low,high):
        assert isinstance(low,int) and isinstance(high,int) and low<=high
        x=cls.__new__(cls)
        x.lo=low;x.hi=high
        return x

    def __init__(self,x):
        if isinstance(x,I):
            self.lo=x.lo;self.hi=x.hi
        elif isinstance(x,int):
            self.lo=self.hi=x*UNIT
        else:
            assert isinstance(x,Fraction)
            self.lo=x.numerator*UNIT//x.denominator
            self.hi=-((-x.numerator*UNIT)//x.denominator)

    @staticmethod
    def span(x,y):
        return I.raw(I(x).lo,I(y).hi)

    def __neg__(self):
        return I.raw(-self.hi,-self.lo)

    def __add__(self,other):
        b=I(other)
        return I.raw(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__

    def __sub__(self,other):
        return self+-I(other)

    def __rsub__(self,other):
        return I(other)+-self

    def __mul__(self,other):
        b=I(other)
        a=(self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi)
        return I.raw(min(a)//UNIT,-(-max(a)//UNIT))
    __rmul__=__mul__

    def __pow__(self,n):
        if n==2:
            m=max(self.lo*self.lo,self.hi*self.hi)
            l=0 if self.lo<=0<=self.hi else min(self.lo*self.lo,self.hi*self.hi)
            return I.raw(l//UNIT,-(-m//UNIT))
        if not isinstance(n,int) or n<0:raise ValueError(n)
        if n==0:return I(1)
        if n==1:return self
        return (self**2)**(n//2)*(self if n%2 else 1)

    def inv(self):
        if self.lo<=0<=self.hi:raise ZeroDivisionError
        a=UNIT*UNIT
        return I.raw(a//self.hi,-(-a//self.lo))

    def __truediv__(self,other):
        return self*I(other).inv()

    def __rtruediv__(self,other):
        return I(other)*self.inv()

    def sqrt(self):
        if self.lo<0:raise ValueError('negative radicand')
        a=isqrt(self.lo*UNIT);b=isqrt(self.hi*UNIT)
        return I.raw(a,b+int(b*b<self.hi*UNIT))

    def __gt__(self,other):return self.lo>I(other).hi
    def __ge__(self,other):return self.lo>=I(other).hi
    def __lt__(self,other):return self.hi<I(other).lo
    def __le__(self,other):return self.hi<=I(other).lo

    def __float__(self):
        return (self.lo+self.hi)/(2*UNIT)
    def __repr__(self):
        return f'I({self.lo/UNIT:.12g},{self.hi/UNIT:.12g})'
