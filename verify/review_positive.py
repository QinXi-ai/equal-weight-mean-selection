"""Positive correction kernels and padded antiperiodic signs.

All support bounds use the actual g scale.  Cf. REVIEW_POSITIVE_ZH.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO

from review_local_mass import ceil, up
from review_sign_verify import replay


@lru_cache(None)
def raw_heights():
    with redirect_stdout(StringIO()):
        raw=replay(Path(__file__).with_name('review_signs_128_v1.jsonl'),128)
    return (0,)+tuple(raw[j] for j in range(1,129))


@lru_cache(None)
def heights():
    raw=raw_heights()
    return (0,)+tuple(min(raw[j] for j in range(i,129)) for i in range(1,129))


def prefixes(n):
    """A zero column goes in the denominator-free position at the junction."""
    assert isinstance(n,int) and 0<=n<=128
    return F(heights()[n])


def signed(n,nh,lo,op,g):
    """Full positive-kernel matching; pair signs anticorrelated.

    n is the upper bound on activated labels (not blocks); nh upper-bounds
    labels with score larger than op.  All signed coefficients are real g.
    """
    assert 0<=op<=g and -g<=lo<=op and nh>=0
    h=prefixes(n)
    c=max(0,-lo)
    p=op+2*c
    return h,min((g+2*c)*h,p*h+nh*(g-op))


@lru_cache(None)
def joint_sign(n,nh,lo,op,g):
    """Same count upper as signed(), clipped pair weights where beneficial.

    The proof includes the price for nonzero virtual coefficients when the
    singleton interval extends below zero.  The inputs n,nh are integers.
    """
    assert 0<=op<=g and -g<=lo<=op and nh>=0
    h=prefixes(n)
    c=max(0,-lo)
    weight=F(0)
    raw=raw_heights()
    for L in range(1,n+1):
        for r in range(1+L//2):
            k=L-r
            # Baseline allows a zero pad between pairs and singles.
            hk=prefixes(k)
            # Altered virtual coefficients -c put the interval cut below
            # the first singleton.  Their actual removal is charged.
            extra=min(c*(m-k) for m in range(k,129) if raw[m]<=h)
            def score(cap):
                cap=max(cap,c)
                if not r:
                    # A singleton-only signed list may have negative terms.
                    # A zero before the first term makes a negative jump.
                    return min((cap+c)*hk,cap*h+extra)
                return min((cap+2*c)*hk,cap*h+r*c+extra)
            v=min(score(g),score(op)+min(L,nh)*(g-op))
            weight=max(weight,v)
    return h,ceil(weight)


def simple(w,wh,lo,op,g,high):
    """Separate high/low activation with a single count law in each."""
    assert 0<=wh<=w and lo<=op<=g and lo<=high<=g
    # wh upper-bounds high mass only.  Low mass may still equal w.
    a0=max(2,up(2*w)+F(5,4))
    a1=max(2,up(2*wh)+F(5,4)) if wh else 0
    d0=ceil(min(a0+a1,up(4*w)+4))
    n=int((2*w+d0)//1)
    nh=int((2*wh+a1)//1)
    h0,h1=signed(n,nh,lo,op,g)
    d1=ceil(max(op,abs(lo))*a0+g*a1+2*(op-lo)*w+2*(g-high)*wh)
    return n,nh,ceil((d0+h0)/2),ceil((d1+h1)/2)


boxes=[
    dict(m='22.51',U='.909',minus='.28',g='.11926',high='.03089',
         lo='-.02301',op='.06455',beta='.004497',t='.13322'),
    dict(m='18.97',U='.894',minus='2.09',g='.13973',high='.05829',
         lo='.04185',op='.08562',beta='.001454',t='.09161'),
]


def box(index):
    p={k:F(v) for k,v in boxes[index].items()}
    p['w']=ceil((1-p['lo'])*p['U']*p['m'])
    p['wh']=ceil((1-p['high'])*p['U']*p['minus'])
    return p


def unit(x):
    return -int((-x*10**6)//1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    H=heights()
    print("padded sign bounds n through h",
          {h:max(j for j,x in enumerate(H) if x<=h) for h in range(1,max(H)+1)})
    for i in range(2):
        p=box(i)
        n,nh,s0,s1=simple(*(p[k] for k in ('w','wh','lo','op','g','high')))
        print('sign only',i+1,tuple(map(unit,joint_sign(n,nh,p['lo'],p['op'],p['g']))))
        print('reference',i+1,'mass per million',unit(p['w']),unit(p['wh']),
              'active',n,nh,'count',unit(s0),'weighted',unit(s1))
