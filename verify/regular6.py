"""Verifier parameters for the n=6 regular range."""
from certificate import *
def cells():
    n=6
    for d in range(16,23):
        b=F(d+1-n,d)
        theta=F(n,d+1)
        grid=(F(0),theta*F(70,100),theta*F(86,100),theta) if d==16 else (F(0),theta*F(77,100),theta)
        yield f'n{n}_d{d}',d,n,b,grid,None
INF=('n6_inf',24,6,11,(2,3))
def replay():
    if not __debug__:raise RuntimeError("Run without -O")
    count=sum(read_cell(*args)for args in cells())+read_inf(*INF)
    print('PASS n=6 d>=16 laws',count)
if __name__=='__main__':replay()
