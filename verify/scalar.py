"""Scalar cells at d<=3. Unlike the positive-kappa formula, zero high indices remain high."""
from certificate import *
def tasks(n):
    assert n>=3
    b=F(n,2*n-1)
    D=2*n-1
    for L in range(1,5):
        for k in range(5-L):
            for r in partitions(D,L,0):
                prof=((F(1,2),F(0)),)*k
                yield k,r,target(prof,r,b,n)

def replay(n):
    if not __debug__:raise RuntimeError("Run without -O")
    key=f'n{n}_scalar'
    size=0;hits=0
    with gzip.open(path(key),'rt',encoding='ascii') as f:
        for k,r,(A,Y,N) in tasks(n):
            hits+=exact_pair(A,Y,N,f)
            size+=1
        assert not f.read()
    print('PASS scalar n',n,'1<=d<=3','laws',size,'atoms',hits,flush=True)
    return size
if __name__=='__main__':
    import sys
    for n in sys.argv[1:]:replay(int(n))
