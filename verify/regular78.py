"""Rational settings for the n=7,8 regular-simplex ranges."""
from certificate import *
def cells(n):
    assert n in (7,8)
    for d in range(*{7:(19,31),8:(23,35)}[n]):
        b=F(d+1-n,d)
        theta=F(n,d+1)
        kk={19:(669,792,854),20:(686,851)}.get(d,(740,)) if n==7 else {23:(652,846),24:(657,868)}.get(d,(705,))
        grid=(F(0),)+tuple(theta*F(t,1000) for t in kk)+(theta,)
        yield f'n{n}_d{d}',d,n,b,grid,None
INF={7:('n7_inf',32,7,11,(2,3,4)),8:('n8_inf',36,8,13,(2,3,4,5))}
def replay(n):
    if not __debug__:raise RuntimeError("Run without -O")
    count=sum(read_cell(*args) for args in cells(n))+read_inf(*INF[n])
    print('PASS regular n',n,'laws',count)
if __name__=='__main__':
    import sys
    replay(int(sys.argv[1]))
