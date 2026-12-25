"""Replay the 7 <= r <= 8 small-variance bound with the band-7 profile."""
from fractions import Fraction as F
from functools import lru_cache
from sys import argv
import review_band7 as profile
import review_local_small10 as old


@lru_cache(8192)
def branch(a,h,x):
    y=profile.branch(profile.F(a),profile.F(h),profile.F(x))
    return F(int(y.numerator),int(y.denominator))


def small_caps(data):
    names='T C U H b tau defect e z Vmax'.split()
    c=dict(zip(names,map(F,'.4 .217 .487 .37 .778 .273 .76 .91 .823 8.14'.split()),strict=True))
    for k,v in c.items():
        val=data[k] if k!='Vmax' else max(data['peak'],data['V'])
        if k in profile.minimum:assert val>=v,(k,val,v)
        else:assert val<=v,(k,val,v)
    return c


def verify(cut=F('.17'),actual=F('.175'),rate=F('.29')):
    profile.preliminary()
    data=profile.verify(7,8,0,'.823','.08')
    assert data
    c=small_caps(data)
    cut,actual,rate=map(F,(cut,actual,rate))
    assert actual>=cut>0 and 0<=rate<1
    assert actual**2*(1-rate*c['e'])>=cut**2*(1-old.fall*c['e'])
    # Reuse the established four-dimensional box arithmetic with the
    # rational branch and the just-proved row. Restore every module setting.
    saved=old.branch,old.spec,old.cases
    try:
        old.branch=branch
        old.spec=lambda r:c if r==7 else None
        old.cases={7:(8,cut)}
        old.verify(7)
    finally:
        old.branch,old.spec,old.cases=saved
    print('PASS small-variance hypothesis for actual cut',actual,'rate',rate)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify(*argv[1:])
