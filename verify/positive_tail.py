"""Unbounded dimensions via two-variable forward differences after zero restoration."""
import gzip, sys, time
from certificate import exact_pair,path
from unbounded import partitions, coeff, cleared

TABLE={9:(45,15,(2,3,4,5,6)),10:(53,17,(2,3,4,5,6,7)),
       11:(62,19,(2,3,4,5,6,7,8)),12:(72,21,(2,3,4,5,6,7,8,9))}


def blocks(N,L,n):
    # k middle nodes, g right endpoints. k+g+L>=N. No zero nodes.
    K=max(n,N-L)
    for k in range(K+1):
        lo=max(0,N-L-k)
        upper=max(n,lo)
        for g in range(lo,upper+1):
            yield (k,g,0),(k==K,g==upper,False)


def checks(N,n,D,factors):
    assert N>max((2*n,D)+factors) and D>=2
    for L in range(1,D+1):
        pieces=tuple(blocks(N,L,n))
        for k in range(N-L+n+2):
            for g in range(N-L+n+2):
                num=sum((k==a or u and k>a)and (g==b or v and g>b)
                        for (a,b,_),(u,v,_) in pieces)
                assert num==int(k+g+L>=N)
        for (a,b,o),(u,v,h)in pieces:
            assert not o and not h and (not u or a>=n) and (not v or b>=n)
            assert a+b+L>=N


def systems(N,n,D,factors,edge=False):
    for L in range(1,D+1):
        pieces=list(blocks(N,L,n))
        tags={0,1,n-1,n,N-L,N-L-1,N-L-n,(N-L)//2}
        pieces.sort(key=lambda x:-x[0][0])
        if edge:
            pieces=[(x,c)for x,c in pieces if x[0]in tags and any(c)]
        for r in partitions(D,L):
            for base,can in pieces:
                rows=None
                for j,A,Y,M in coeff(base,can,r,n,4+len(factors),factors):
                    if rows is None:rows=A
                    assert A==rows and Y[0]==1
                    yield L,r,base,can,j,A,Y,M
            cleared.cache_clear()


def replay(n):
    if not __debug__:raise RuntimeError('Run without -O')
    N,D,fac=TABLE[n]
    key=f'n{n}_posinf'
    checks(N,n,D,fac)
    total=hits=0
    with gzip.open(path(key),'rt',encoding='ascii')as f:
        for L,r,base,can,j,A,Y,M in systems(N,n,D,fac):
            hits+=exact_pair(A,Y,M,f)
            total+=1
        assert not f.read()
    print('PASS unbounded',key,'n',n,'m>=',N,'laws',total,'atoms',hits,flush=True)
    return total


def test(N,n,D,fac):
    from generate import solve
    t=time.monotonic()
    for i,(L,r,b,c,j,A,Y,M)in enumerate(systems(N,n,D,fac,edge=True),1):
        if not solve(A,Y,M):
            print('failed edge',N,n,D,fac,L,r,b,c,j,i,flush=True)
            return False
    print('edge sample OK',N,n,D,fac,i,round(time.monotonic()-t,2),flush=True)
    return True


def build(n):
    from generate import solve
    from resume import write
    N,D,fac=TABLE[n]
    def gen(seq):
        last=None
        for L,r,base,can,j,A,Y,M in systems(N,n,D,fac):
            if L!=last:
                print('parts',L,flush=True)
                last=L
            line=next(seq,None)
            if line is None:
                line=solve(A,Y,M)
                if not line:raise ArithmeticError((n,N,D,fac,L,r,base,can,j))
            yield line
    return write(f'n{n}_posinf',gen,lambda:replay(n))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    what,n=sys.argv[1],int(sys.argv[2])
    if what=='check':replay(n)
    elif what=='build':build(n)
    elif what=='edge':
        N,D,fac=TABLE[n]
        test(N,n,D,fac)
    else:raise ValueError(what)
