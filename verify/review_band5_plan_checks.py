"""Compare the complete original coefficient-corner search to the triangle order."""
from collections import Counter
from random import Random
from anchor_rational import F
from review_band5_plan import Apply
import review_band5_direction as direction


def verify():
    rng=Random(201905)
    stats=Counter()
    tilts=tuple(map(F,('1','.75','.6','.5','.45','.4','.35','.3')))
    for _ in range(300):
        def rect():
            l,h=sorted(F(rng.randrange(-240,270),1000) for i in range(2))
            a,b=sorted(F(rng.randrange(-140,870),1000) for i in range(2))
            return tuple((r,s) for r in (l,h) for s in (a,b))
        low=F(rng.randrange(-140,120),1000)
        high=F(rng.randrange(170,260),1000)
        L,U=(F(rng.randrange(80),10) for _ in range(2))
        a=Apply(F(rng.randrange(35,82),100),[rect() for j in range(4)])
        v,G,f=F(1,3),F(1,10),F(2,3)
        old={}
        for h in tilts:
            if h*high<low:continue
            bound=direction.linear(low,high,h,0,U,L)
            raw=a(bound)
            assert a.evaluate(low,high,L,U,h)==raw
            old[h]=direction.evaluate(*raw,v,G,f)
            stats['thetas']+=1
        data=a.schedule(low,high,U,L,tilts,v,G,f)
        assert data==old
        assert list(data)==sorted(old,key=lambda t:old[t][-1])
        for mask in (0,1,255,rng.randrange(256),rng.randrange(256)):
            admissible={h for j,h in enumerate(tilts) if (mask>>j)&1}
            trial=next((row for h,row in data.items() if h in admissible),None)
            expect=min((row for h,row in old.items() if h in admissible),
                       key=lambda row:row[-1],default=None)
            assert trial==expect
            stats['selections']+=1
        stats['rectangles']+=len(a.ranges)
    assert stats['thetas']>=1700 and stats['selections']==1500
    print('PASS triangular extrema, order and masked selection',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
