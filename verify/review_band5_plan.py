"""Rank the same directional choices before testing the latent law.

The rectangular regression maximum over a triangular cap is evaluated
at the three triangle vertices. Candidate ties retain their original order.
"""
from collections import Counter
from sys import argv
from anchor_rational import F,hi
import review_band5_jointgeom as pipeline
import review_band5_exact as exact
import review_band5_direction as direction
import review_band6_joint as joint
import review_band6_bins as bins

g=pipeline.g
stats=Counter()


def vertices(low,high,L,U,h):
    assert low<high and min(L,U)>=0 and 0<h<=1
    a=(2+U)/h
    b=2+h*L
    return ((-L-U,-low*L-high*U),(a-U,low*a-high*U),(b-L,high*b-low*L))


def support(rect,z):
    l,h,u,v=rect
    return max((h if x>=0 else l)*x+(v if y>=0 else u)*y for x,y in z)


class Apply:
    def __init__(self,den,rects):
        assert den>0 and len(rects)==4
        self.den,self.rects=den,rects
        data=[]
        for row in rects:
            (l,u),(l2,v),(h,u2),(h2,v2)=row
            assert l==l2<=h==h2 and u==u2<=v==v2
            data.append((l,h,u,v))
        self.ranges=tuple(data+[(-h,-l,-v,-u) for l,h,u,v in data[:3]])

    def __call__(self,bound):
        return direction.directional(self.den,self.rects,bound)

    def evaluate(self,low,high,L,U,h):
        z=vertices(low,high,L,U,h)
        qp,wp,e,ea,qn,wn,ep=(hi(support(rect,z)/self.den) for rect in self.ranges)
        return max(qp,qn),max(wp,wn),e,ea,ep,max(wp,wn-2),wn

    def schedule(self,low,high,U,L,tilts,v,G,f):
        data={}
        for h in tilts:
            assert 0<h<=1
            if h*high<low:continue
            y=self.evaluate(low,high,L,U,h)
            data[h]=direction.evaluate(*y,v,G,f)
        stats['requests']+=1
        stats['options']+=len(data)
        return dict(sorted(data.items(),key=lambda pair:pair[1][-1]))


def regression(*args):
    data=joint.rectangles(*args)
    return Apply(*data) if data is not None else None


raw_sel=bins.selector


def selector(*args):
    stats['trials']+=1
    ok=raw_sel(*args)
    stats['success']+=int(ok)
    return ok


def run(*args,**kwargs):
    assert args[-1]=='mean'
    old=exact.raw_regression,bins.selector
    try:
        exact.raw_regression,bins.selector=regression,selector
        print('ranked triangle vertices',flush=True)
        return pipeline.run(*args,**kwargs)
    finally:
        exact.raw_regression,bins.selector=old
        print('triangle counts',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
