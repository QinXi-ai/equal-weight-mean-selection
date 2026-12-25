"""Uniform-in-budget bridge for the intermediate dimensions."""
from fractions import Fraction as F
import sys
from finite_bridge_thin import (values,low,high,I,UNIT,lower,upper,anchor,Guard,
    baseline,complement,branch_intervals,aggregate,load_bands,write_rows,
    reader,Path,plus,mul,times,proves)
from finite_bridge_geometry import Geometry
from finite_bridge_twin import trial,HEAD,save


def geometry(d,n,end,X,z,log=None):
    """Every budget >= n, with b_d bounded below by this X/d."""
    g=Geometry(d,n,X)
    b=g.lam
    if not (b*n>1 and 2*b>1+b/n and b*d>=d+1-n and
            g.theta<F(1,2) and g.tau<F(1,2) and 0<z<F(1,2)):return False
    sig=(g.tau-(1-b))/(1-2*g.tau)
    c=(b/n+sig*sig)/(b*b)
    if not (sig>=0 and c<1 and 1+sig<=2*b*(1+I(1-c).sqrt())):return False
    if not g.small():return False
    if log is not None:log.append('small')
    if not g.level(d,1/(2*b),F(3*n,4)):return False
    if log is not None:log.append('quarter')
    a=F(n,4)
    cap=max(g.tau,1/(4*b-1/a))
    if not cap<F(1,2):return False
    for i in (16,17,18,19,20,21,22,23,24,25,26,27):
        q=F(i,32)
        A=n*q
        L=2*z-(2-1/b)*z*z+1-1/b-2*z/(A+z)
        if not (A>=2 and L>0 and
                L*L>(1/A-F(1,n))*(1/b-4*A*z/(A+z))):continue
        if log is not None:log.append(('dual',q))
        if g.level(d,cap,n*(1-q)):return True
        break
    return False


def integers(m,h,a,v,g,width,secondary,log):
    return False


def check(d,n,n1,h,H,m,z=None,log=None):
    v=trial(d,n,h,H,m,z,log,end=n1,broad=sys.modules[__name__])
    if v is not None or n!=n1:return v
    return trial(d,n,h,H,m,z,log,end=n1)


def start(d):
    n=int(2*d**(2/3))
    while n**3<8*d*d:n+=1
    while (n-1)**3>=8*d*d:n-=1
    assert (n-1)**3<8*d*d<=n**3
    return n


def midpoint(n,r):
    return 2*n if r is None else max(n,min(r-1,2*n*r//(n+r)))


def candidates(d,n,r,h,allow=True,depth=0):
    if depth>22:raise ArithmeticError((d,n,r,h))
    vv=values(d,n,r,h)
    if vv is None:allow=False
    if allow or n==r:
        if vv is not None:
            X,g,p,cap=vv
            H=h if float(p)>h-.5 else h-1
            for a in ((H,2*h-1-H) if n==r else (H,)):
                start_m=h+a
                for m in dict.fromkeys((start_m,2*a+1,2*a,2*a+2)):
                    if not h<m<=min(n,d):continue
                    log=[]
                    if check(d,n,r,h,a,m,None,log) is not None:
                        yield (d,n,r,h,a,m,None)
                        return
                    if len(log)<3:break
        if n==r:
            raise ArithmeticError(('single miss',d,n,h))
    mid=midpoint(n,r)
    yield from candidates(d,n,mid,h,depth=depth+1)
    yield from candidates(d,mid+1,r,h,depth=depth+1)


def row(d):
    data=[]
    for l,r,h in branch_intervals(d,start(d),None):
        data.extend(candidates(d,l,r,h,allow=False))
    assert aggregate(data,{})==[(d,start(d),None)]
    return data


def replay(t):
    d,n,r,h,H,m,z=t
    assert check(d,n,r,h,H,m,z) is not None,t
    return d


def read(path):
    with Path(path).open(encoding='ascii') as file:
        stream=reader(file)
        assert tuple(next(stream))==HEAD
        data=[]
        for d,n,r,h,H,m,z in stream:
            d,n,h,H,m=map(int,(d,n,h,H,m))
            r=int(r) if r else None
            z=F(z) if z else None
            if data:
                a,b,c=data[-1][:3]
                assert (a<d and c is None and n==start(d)) or (a==d and c is not None and n==c+1)
            else:assert n==start(d)
            data.append((d,n,r,h,H,m,z))
    return data


def main(a):
    from concurrent.futures import ProcessPoolExecutor
    if not __debug__:raise RuntimeError('Do not use -O')
    mode,lo,hi,path,bands,jobs=a[1:]
    dims=range(int(lo),int(hi)+1)
    expected=[(d,start(d),None) for d in dims]
    with ProcessPoolExecutor(max_workers=int(jobs)) as pool:
        if mode=='search':
            data=[]
            for i,x in enumerate(pool.map(row,dims),1):
                data.extend(x)
                if i%5==0 or i==1:
                    print('covered',x[-1][0],'records',len(data),flush=True)
            assert aggregate(data,{})==expected
            save(path,bands,data,{})
        elif mode=='check':
            data=read(path)
            assert aggregate(data,{})==expected==load_bands(bands)
            for i,d in enumerate(pool.map(replay,data,chunksize=5),1):
                if i%250==0:print('checked',i,'through d',d,flush=True)
            print('PASS simultaneous large dimensions',lo,hi,len(dims),
                  'records',len(data),'infinite',len(dims))
        else:raise ValueError('search or check')


if __name__=='__main__':main(sys.argv)
