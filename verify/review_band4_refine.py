"""Fixed small-variance and axis checks with finite support and a quartic defect."""
from sys import argv
from anchor_rational import F
import review_band4_axis as axis
from review_band4_peak import Sharp
from review_band4_delta import certify


class Refined(axis.Fixed):
    sharp=True
    delta=F('.01')

    def preliminary(self):
        assert Sharp.preliminary(self)
        self.small_ok=False

    def water(self,width):
        data=super().water(width)
        if not data:return data
        assert 0<self.delta<=F('.02') and certify(*self.pair,self.delta)
        old=data['defect']
        data['defect']=min(old,self.delta*self.args[1]**2)
        print('scaled defect',old,data['defect'],flush=True)
        return data


def small(d,n,width,cut,fall):
    obj=Refined(d,n)
    obj.preliminary()
    data=obj.water(width)
    return data is not None and (not data or obj.small(data,actual=cut,rate=fall))


def run(mode,delta,*args):
    assert mode in ('small','diag','axis')
    Refined.delta=F(delta)
    if mode=='small':
        width,cut,fall=map(F,args[:3])
        pairs=[tuple(map(int,row.split(','))) for row in args[3:]]
        passed=[p for p in pairs if small(*p,width,cut,fall)]
        print('completed refined small',len(passed),'of',len(pairs),passed,flush=True)
        return pairs and len(pairs)==len(passed)
    old=axis.Fixed
    try:
        axis.Fixed=Refined
        result=axis.run(*args,diag=(mode=='diag'))
        return mode=='diag' or result
    finally:axis.Fixed=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
