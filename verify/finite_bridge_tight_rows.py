"""Additional twin-contact intervals, with adaptive central arcs."""
from fractions import Fraction as F
import finite_bridge_tight as tight
from functools import lru_cache
from finite_bridge_twin import (HEAD, baseline, aggregate, save, complement,
        branch_intervals, values, trial, Counter, Path, reader, load_bands,
        anchor, lower, Guard, I)
from universal_geom_spread import Guard as Spread

centered=False
alternates=()


@lru_cache(maxsize=16384)
def _status(d,n,l,r,z):
    return Spread(d,n,I.raw(l,r)).certify(z)


class Weighted:
    """Share identical geometry certificates across candidate counts."""
    def __init__(self,d,n,X):
        self.args=(d,n,X.lo,X.hi)

    def certify(self,z):
        return _status(*self.args,z)


def check_one(d,n,n1,h,H,m,z=None,log=None):
    for strategy in (tight,*alternates):
        ans=trial(d,n,h,H,m,z,log,end=n1,fine=strategy,guard=Weighted)
        if ans is not None:return ans
    return None


def enough(d,n,n1,X,z):
    if anchor(d,n,lower(X/d),z):return True
    if n1 is None or n1-n>80:return False
    return all(Weighted(d,k,X).certify(z)=='exchange' for k in range(n,n1+1))


def threshold(d,n,n1,X,g):
    b=lower(X/d)
    cap=lower((1-g**2)/2)
    if enough(d,n,n1,X,cap):return True,None
    # The negative-coefficient branch can be refreshed from its upper
    # contact up to the larger of the two zero thresholds.
    if n>=(d+1)/(2*b):
        lo,hi=int(cap*8192),min(4095,int((cap+F(1,22 if centered else 35))*8192)+1)
        if anchor(d,n,b,F(hi,8192)):
            while lo+1<hi:
                mid=(lo+hi)//2
                if anchor(d,n,b,F(mid,8192)):hi=mid
                else:lo=mid
            return True,F(hi,8192)
    if n==n1:
        hi=min(4095,int((cap+F(1,60))*8192))
        lo=int(cap*8192)
        if enough(d,n,n1,X,F(hi,8192)):
            while lo+1<hi:
                mid=(lo+hi)//2
                if enough(d,n,n1,X,F(mid,8192)):hi=mid
                else:lo=mid
            return True,F(hi,8192)
    return False,None


def shrink(d,n,n1,X,g):
    hi=int(lower((1-g**2)/2)*8192)
    lo=hi*3//4
    while lo+1<hi:
        mid=(lo+hi)//2
        if enough(d,n,n1,X,F(mid,8192)):hi=mid
        else:lo=mid
    return F(hi,8192)


def verify(path,base):
    data=[]
    with Path(path).open(encoding='ascii') as f:
        rows=reader(f)
        assert tuple(next(rows))==HEAD
        for d,n,n1,h,H,m,z in rows:
            d,n,h,H,m=map(int,(d,n,h,H,m))
            n1=int(n1) if n1 else None
            z=F(z) if z else None
            if data:
                a,b,c=data[-1][:3]
                assert a<d or (a==d and c is not None and c<n)
            assert not any((n1 is None or l<=n1) and (r is None or r>=n)
                           for l,r in base.get(d,()))
            assert check_one(d,n,n1,h,H,m,z) is not None,(d,n,n1,h,H,m,z)
            data.append((d,n,n1,h,H,m,z))
    return data


@lru_cache(maxsize=4096)
def proposal(d,n,n1,h,small=False):
    if h<5 or n<=h or d<2*h:return None
    vv=values(d,n,n1,h)
    if vv is None:return None
    X,g,p,cap=vv
    contacts=(h,h-1) if float(p)>h-.5 else (h-1,h)
    for H in contacts:
        if H<4:continue
        gs=1-2*H/(X+H)
        works,z=threshold(d,n,n1,X,gs)
        if not works:
            if not small:break
            continue
        ms=(0,1,2,-1,3) if small or centered else ((0,1) if z else (0,))
        def match(zz):
            for m in dict.fromkeys(min(2*H+i,n,d) for i in ms):
                if m<=h:continue
                log=[]
                result=check_one(d,n,n1,h,H,m,zz,log)
                if result is not None:return d,n,n1,h,H,m,zz
                if len(log)<3:break
        ans=match(z)
        if ans is not None:return ans
        if z is None and small and n<=2*h+5:
            ans=match(shrink(d,n,n1,X,gs))
            if ans is not None:return ans
        if not small:break
    return None


def explore(d,n,n1,h,stats,level=0):
    if h<5 or level>21:return
    one=n1==n
    ans=proposal(d,n,n1,h,one)
    if ans is not None:
        stats['lower' if ans[4]==h else 'upper']+=1
        if n1 is None:stats['infinite']+=1
        else:stats['finite']+=n1-n+1
        yield ans
        return
    if one:
        stats['miss']+=1
        return
    b=(n1 if n1 is not None else 1<<38)
    mid=max(n,min(b-1,2*n*b//(n+b)))
    if b-n>8 and all(proposal(d,x,x,h,False) is None for x in (n,mid,b)):
        return
    yield from explore(d,n,mid,h,stats,level+1)
    yield from explore(d,mid+1,n1,h,stats,level+1)


def search(dims,base):
    data=[]
    stats=Counter()
    for d in dims:
        for n,n1 in complement(base.get(d,()),max(8,int(d**(2/3)))):
            for a,b,h in branch_intervals(d,n,n1):
                data.extend(explore(d,a,b,h,stats))
        report=[(a,b) for i,a,b in aggregate(data,{d:base.get(d,[])}) if i==d]
        print('d',d,'row',report,'records',len(data),dict(stats),flush=True)
    return data


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    a=sys.argv
    if '--center' in a:
        import finite_bridge_center as tight
        centered=True
    if '--gradient' in a:
        import finite_bridge_gradient as tight
        centered=True
    if '--offset' in a:
        import finite_bridge_offset as tight
        centered=True
    if '--blend' in a:
        import finite_bridge_center,finite_bridge_gradient
        alternates=(finite_bridge_center,finite_bridge_gradient)
    if '--all' in a:
        import finite_bridge_center,finite_bridge_gradient,finite_bridge_offset
        alternates=(finite_bridge_center,finite_bridge_gradient,finite_bridge_offset)
    if '--basic' in a:
        from universal_geom_guard import Guard as Spread
    if '--extended' in a:
        from universal_geom_center_guard import Guard as Spread
    if '--adaptive' in a:
        from universal_geom_adaptive_guard import Guard as Spread
    if '--minimum' in a:
        from universal_geom_min_guard import Guard as Spread
    if a[1]=='search':
        dims=(range(int(a[2]),int(a[3])+1) if ',' not in a[2]
              else [int(x) for x in a[2].split(',')])
        base=baseline(a[4])
        data=search(dims,base)
        save(a[5],a[6],data,base)
    elif a[1]=='check':
        base=baseline(a[2])
        data=verify(a[3],base)
        assert aggregate(data,base)==load_bands(a[4])
        print('PASS disjoint adaptive arcs',len(data),
              'dimensions',len(set(r[0] for r in data)),
              'infinite',sum(1 for r in data if r[2] is None),
              'finite cells',sum(r[2]-r[1]+1 for r in data if r[2] is not None))
    else:raise ValueError('search or check')
