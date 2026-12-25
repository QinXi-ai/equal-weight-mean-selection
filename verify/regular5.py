"""Exact verification parameters for the regular-simplex range n=5."""
from certificate import *

def cells():
    n=5
    for d in range(12,19):
        b=F(d+1-n,d)
        theta=F(n,d+1)
        inner=None
        if d==12:
            grid=(F(0),F(26,100),F(304,1000),F(1,3),F(342,1000),theta)
            inner=(F(27,88),F(4,11))
        elif d==13:
            grid=(F(0),F(1,2)*theta,F(78,100)*theta,theta)
        else:
            grid=(F(0),theta*F(76,100),theta)
        yield f'n{n}_d{d}',d,n,b,grid,inner

def replay():
    if not __debug__:raise RuntimeError("Run without -O")
    count=sum(read_cell(*args) for args in cells())
    count+=read_inf('n5_inf',20,5,9,(2,))
    print('PASS n=5 d>=12 laws',count)
if __name__=='__main__':replay()
