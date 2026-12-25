"""Additional budgets below the simultaneous large-dimension threshold."""
from fractions import Fraction as F
from functools import lru_cache
import sys
from finite_bridge_large import start,midpoint,integers
from finite_bridge_thin import (I,lower,Guard,values,branch_intervals,aggregate,
    load_bands,reader,Path,complement)
from finite_bridge_twin import trial,HEAD,save


def onset(d):
    n=int(1.4*d**(2/3))
    while 125*n**3<343*d*d:n+=1
    while 125*(n-1)**3>=343*d*d:n-=1
    assert 125*(n-1)**3<343*d*d<=125*n**3
    return n


@lru_cache(maxsize=32768)
def exact_guard(d,n,l,r,z):
    return Guard(d,n,I.raw(l,r)).certify(z)=='exchange'


def geometry(d,n,end,X,z):
    if end is None:return False
    return all(exact_guard(d,i,X.lo,X.hi,z) for i in range(n,end+1))


def check(t,log=None):
    d,n,r,h,H,m,z=t
    return trial(d,n,h,H,m,z,log,end=r,broad=sys.modules[__name__])


def choice(d,n,r,h):
    vv=values(d,n,r,h)
    if vv is None:return None
    X,g,p,cap=vv
    H=h if float(p)>h-.5 else h-1
    for a in (H,2*h-1-H) if n==r else (H,):
        gs=1-2*a/(X+a)
        cap=lower((1-gs*gs)/2)
        for m in dict.fromkeys(min(n,i) for i in (h+a,2*a+1,2*a,2*a+2)):
            log=[]
            t=(d,n,r,h,a,m,None)
            if check(t,log) is not None:return t
            if len(log)<3:break
        if n!=r or n>2*h+2:continue
        # A smaller cap can keep the second component inside [0,1].
        lo,hi=int(cap*12000),int(cap*16384)
        if not geometry(d,n,n,X,F(hi,16384)):continue
        while hi-lo>1:
            mid=(lo+hi)//2
            if geometry(d,n,n,X,F(mid,16384)):hi=mid
            else:lo=mid
        t=(d,n,r,h,a,n,F(hi,16384))
        if check(t) is not None:return t
    return None


def candidates(d,n,r,h,first=True):
    if n==r or not first:
        t=choice(d,n,r,h)
        if t is not None:
            yield t
            return
        if n==r:return
    mid=midpoint(n,r)
    yield from candidates(d,n,mid,h,False)
    yield from candidates(d,mid+1,r,h,False)


def row(d):
    data=[]
    for n,r,h in branch_intervals(d,onset(d),start(d)-1):
        data.extend(candidates(d,n,r,h))
    return data


def replay(t):
    assert check(t) is not None,t
    return t[0]


def read(path):
    with Path(path).open(encoding='ascii') as file:
        stream=reader(file)
        assert tuple(next(stream))==HEAD
        data=[]
        for d,n,r,h,H,m,z in stream:
            d,n,r,h,H,m=map(int,(d,n,r,h,H,m))
            z=F(z) if z else None
            assert onset(d)<=n<=r<start(d)
            if data:
                a,b,c=data[-1][:3]
                assert a<d or (d==a and c<n)
            data.append((d,n,r,h,H,m,z))
    return data


def status(data,base):
    bands=aggregate(data,base)
    holes=[]
    for d in base:
        own=[(n,r) for i,n,r in bands if i==d]
        holes.extend((d,n,r) for n,r in complement(own,onset(d)))
    print('additional records',len(data),'budget points',sum(t[2]-t[1]+1 for t in data),
          'open intervals',len(holes),'open cells',sum(r-n+1 for d,n,r in holes),
          'max ratio',max(n/d**(2/3) for d,n,r in bands if r is None))
    print('first unfilled',holes[:10])


def main(a):
    from concurrent.futures import ProcessPoolExecutor
    if not __debug__:raise RuntimeError('Do not use -O')
    mode,lo,hi,path,bands,jobs=a[1:]
    dims=range(int(lo),int(hi)+1)
    base={d:[(start(d),None)] for d in dims}
    with ProcessPoolExecutor(max_workers=int(jobs)) as pool:
        if mode=='search':
            data=[]
            for d,x in zip(dims,pool.map(row,dims)):
                data.extend(x)
                if d%5==0 or d==int(lo):
                    print('visited',d,'records',len(data),'latest',aggregate(x,{d:base[d]}),flush=True)
            save(path,bands,data,base)
        elif mode=='check':
            data=read(path)
            assert all(t[0] in dims for t in data)
            assert aggregate(data,base)==load_bands(bands)
            for i,d in enumerate(pool.map(replay,data,chunksize=4),1):
                if i%300==0:print('checked',i,'through d',d,flush=True)
            print('PASS lower budget dimensions',lo,hi)
        else:raise ValueError('search or check')
    status(data,base)


if __name__=='__main__':main(sys.argv)
