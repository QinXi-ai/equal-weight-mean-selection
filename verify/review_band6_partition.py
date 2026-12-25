"""Half-integer radius and optional refinement in chi, on the same full box."""
from collections import Counter
from sys import argv
from anchor_rational import F,sqrt,hi,lo
import review_band6_slope as slope
import review_band6_chi as chi
import review_band6_axis as runner

g=slope.g


def radius(f,skew,V):
    t=f*(1+skew)
    v=V+2*f*f*skew*(1+skew)
    raw=hi(1+sqrt(v))
    m=1+sqrt(1+4*(v+t))
    r=F(-((-m)//1),2)
    if r>=1+t and r*(r-1)>=v+t:
        return min(raw,r)
    return raw


def coupled(box,stats,maxsplit):
    def verify(B0,B1,y0,y1,x0,x1,debug=False):
        b=B0,B1,y0,y1,x0,x1
        initial=box(*b,debug=debug)
        if debug or isinstance(initial,dict):return initial
        size=max((B1-B0)/(B1+F('.1')),3*(y1-y0),x1-x0)
        if size>F('.24') or not maxsplit:return initial
        maxdepth=min(maxsplit,1+sum(size<=t for t in (F('.14'),F('.08'),F('.04'),F('.02'))))
        interval=g.capBackup[0],g.ubChi
        old=g.truT
        result={}
        measure=F(0)
        ls,hs=interval
        assert 0<ls<=hs<=1
        mid=(ls+hs)/2
        todo=[(ls,mid,1),(mid,hs,1)]
        while todo:
            left,right,d=todo.pop()
            with chi.restrict(left,right) as inside:
                try:
                    g.truT=max(old,(1-right)/g.stz)
                    r=box(*b) if inside else {}
                finally:
                    g.truT=old
            if isinstance(r,dict):
                stats['leaf',d]+=1
                measure+=right-left
                for k,v in r.items():result[k]=max(result.get(k,F(0)),v)
            elif d<maxdepth:
                mid=(left+right)/2
                todo.extend(((left,mid,d+1),(mid,right,d+1)))
            else:
                stats['failed',d]+=1
                return r
        assert measure==hs-ls and interval==(g.capBackup[0],g.ubChi)
        stats['rescued',initial]+=1
        return result
    return verify


def run(*args,maxsplit=4):
    original=runner.axis.verify
    assert not hasattr(g,'radius_bound')
    stats=Counter()
    def verify(depth,limit):
        old=g.box
        try:
            g.box=coupled(old,stats,maxsplit)
            return original(depth,limit)
        finally:
            g.box=old
    try:
        print('half-grid radius and chi partition',maxsplit,flush=True)
        g.radius_bound=radius
        runner.axis.verify=verify
        return slope.run(*args)
    finally:
        print('chi counts',stats,flush=True)
        del g.radius_bound
        runner.axis.verify=original


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':
        g.radius_bound=radius
        try:chi.probe(*argv[2:])
        finally:del g.radius_bound
    elif not run(*argv[2:],maxsplit=int(argv[1])):raise SystemExit(1)
