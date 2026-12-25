"""Optional subpartition by chi. This refines only the input constraints."""
from sys import argv
from contextlib import contextmanager
from anchor_rational import F,hi,lo,root,sqrt
import review_band6_slope as slope
import review_band6_diag as diag
import review_band6_axis as runner

g=slope.g


@contextmanager
def restrict(left,right):
    old=g.capBackup,g.ubChi,g.ubT,g.ubU,g.ubH,g.ubC,g.ubG
    try:
        low,Gplus,sig,tup,Tmax,Scap,Gfloor,emin=g.capBackup
        assert low<=left<=right<=g.ubChi
        R,S=g.chiN
        l=max(g.truT,(1-right)/g.stz)
        h=min(tup/S**2,(1-left)/g.stx)
        g.ubChi=right
        g.ubT=max(g.ubT,lo(l*R**2))
        g.ubC=max(g.ubC,lo(g.ubT*left))
        g.ubH=max(g.ubH,root(g.ubC*g.ubU))
        g.ubG=max(g.ubG,lo(root(g.ubU*left/h)/S))
        Gplus=min(Gplus,hi(sqrt(g.down_top*right/l)/R))
        sig=min(sig,hi(g.stz*sqrt(g.down_top*h/left)/R))
        tup=min(tup,hi(h*S**2))
        emin=max(emin,lo(g.kap*l*g.ubH/(S*g.down_top*(1-2*l/S))))
        g.capBackup=left,Gplus,sig,tup,Tmax,Scap,Gfloor,emin
        yield g.ubT<=tup and left<=right and l<=h
    finally:
        g.capBackup,g.ubChi,g.ubT,g.ubU,g.ubH,g.ubC,g.ubG=old


def diagnostic(depth,limit):
    for point in diag.points:
        left=g.capBackup[0]
        right=g.ubChi
        b=tuple(map(F,point))
        print('point',point,'all',g.box(*b) if isinstance(g.box(*b),str) else 'ok',flush=True)
        for i in range(10):
            l=left+(right-left)*i/10
            h=left+(right-left)*(i+1)/10
            with restrict(l,h) as inside:
                if not inside:continue
                result=g.box(*b)
                if not result:continue
                raw=g.box(*b,debug=True)
                follow=[g.newG,g.Gmin,g.H,g.U,g.newT,g.tup,g.Scap,g.Gfloor]
                print(i,round(float(l),4),round(float(h),4),
                      result if isinstance(result,str) else round(float(result['ratio']),4),
                      raw if isinstance(raw,str) else round(float(raw.get('ratio',0)),4),
                      tuple(round(float(v),4) for v in follow),flush=True)
    return False


def probe(*args):
    old=runner.axis.verify
    try:
        runner.axis.verify=diagnostic
        return slope.run(*args)
    finally:
        runner.axis.verify=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    probe(*argv[1:])
