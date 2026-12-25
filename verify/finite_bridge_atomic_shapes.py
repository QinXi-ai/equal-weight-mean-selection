"""Search the contact-law side alone. No row here is a certificate."""
from fractions import Fraction as F
import sys
from finite_bridge_twin import trial,choose,values,baseline,load_bands
from finite_bridge_frontier import propose
from finite_bridge_tight_rows import tight
import finite_bridge_center as center
import finite_bridge_gradient as gradient
import finite_bridge_offset as offset


class ShapeOnly:
    @staticmethod
    def geometry(*args):return True


class SkipGuard:
    def __init__(self,*_):pass
    def certify(self,*_):return 'exchange'


def find(d,n):
    h=choose(d,n)
    if h<4 or h>=n or 2*h>d:return
    vv=values(d,n,n,h)
    if not vv:return
    X,g,p,_=vv
    H=h if float(p)>h-.5 else h-1
    m0=min(n,int(float(1+(d-1)/(1+X/n))-1e-10))
    hints=[]
    for a in (H,2*h-1-H):
        for m in range(m0,max(h,m0-3),-1):
            for z in propose(d,n,h,X,g,p,a,m):
                hints.append((z,a,m))
    for z,a,m in sorted(hints,reverse=True):
        log=[]
        for tool in (tight,gradient,offset,center):
            if trial(d,n,h,a,m,z,log,end=n,fine=tool,guard=SkipGuard) is not None:
                return (d,n,h,a,m,z,tool.__name__)
            if not log or log[-1][0] not in ('absorb','tight','deviation','center','gradient','offset'):break


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    targets,source,lo,hi,dest=sys.argv[1:]
    base=baseline(source)
    with open(dest,'w',encoding='ascii') as out:
        print('d,n,h,H,m,cap,shape_only',file=out)
        for d,l,r in load_bands(targets):
            if not int(lo)<=d<=int(hi):continue
            for n in range(l,r+1):
                if any(a<=n and (c is None or c>=n) for a,c in base.get(d,())):continue
                rec=find(d,n)
                if rec:print(*rec,sep=',',file=out,flush=True)
