"""Exact parameters for n=9. Indexing of dimensions uses d=m-1."""
from fractions import Fraction as F
from certificate import read_cell
import positive_tail
import nested

N=9
ONSET=26
CUTS={
    27:(630,780),
    28:(664,714),
    **{d:(700,)for d in range(29,43)},
    43:()
}

def cell(d):
    n=N
    th=F(n,d+1)
    b=F(d+1-n,d)
    g=(F(0),)+tuple(F(i,1000)*th for i in CUTS[d])+(th,)
    return f'n{n}_d{d}',d,n,b,g,None


def cells():
    assert sorted(CUTS)==list(range(ONSET+1,positive_tail.TABLE[N][0]-1))
    for d in sorted(CUTS):yield cell(d)


def replay():
    if not __debug__:raise RuntimeError('Run without -O')
    size=nested.run(N,ONSET)+sum(read_cell(*args) for args in cells())+positive_tail.replay(N)
    print('PASS regular n',N,'laws',size,flush=True)


if __name__=='__main__':
    import sys
    if len(sys.argv)==1:replay()
    elif sys.argv[1]=='build':
        from resume import exact_cell
        for d in map(int,sys.argv[2:]):
            print('begin n9 regular',d,flush=True)
            if d==ONSET:nested.run(N,d,True)
            else:exact_cell(cell(d))
    else:
        for d in map(int,sys.argv[1:]):
            if d==ONSET:nested.run(N,d)
            else:read_cell(*cell(d))
