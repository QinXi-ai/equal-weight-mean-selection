"""Check the centered optimal subset bound with no nested greedy-prefix assumptions."""
from sys import argv
import review_peel
import review_band5_small as small
from review_band4_bridge import PAIRS
from review_band4_water import Target
from anchor_rational import F


def full(nominal):
    small.profile.preliminary()
    data=small.profile.verify('5','6','.787','.856','.025')
    return data and small.verify(data,'5','6','.787','.856',nominal,'.185')


def fixed(d,n,nominal):
    target=Target(d,n)
    assert target.preliminary()
    data=target.water(F('.0125'))
    return data and target.small(data,nominal=F(nominal))


def run(names):
    original=review_peel.prefix
    try:
        review_peel.prefix=lambda frac,*args:frac
        nominal='.16' if names[:1]==['legacy'] else '.179'
        if names[:1]==['legacy']:names=names[1:]
        print('centered subset without prefix correction',F.__name__,nominal,flush=True)
        assert F('.185')*(1-F('.29')*F('.625'))>=F(nominal)*(1-F('.625')/4)
        assert F('.185')**2*(1-F('.29')*F('.625'))>=F(nominal)**2*(1-F('.625')/4)
        names=names or ['full']+[f'{d},{n}' for d,n in PAIRS]
        done=[]
        for name in names:
            ok=full(nominal) if name=='full' else fixed(*map(int,name.split(',')),nominal)
            if ok:done.append(name)
        print('completed without prefix',len(done),'of',len(names),done,flush=True)
        return len(done)==len(names)
    finally:
        review_peel.prefix=original


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(argv[1:]):raise SystemExit(1)
