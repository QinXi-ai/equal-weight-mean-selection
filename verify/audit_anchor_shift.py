from fractions import Fraction as F
from collections import Counter
from functools import lru_cache

import guard_anchor_shift as guard
from anchor_rational import F as Q
from audit_range_cost import audit_one,onset,squared_branch,above,envelope_upper


@lru_cache(None)
def caps(R,end,x,z,width):
    return guard.water.verify(R,end,x,z,width)


def config(R,end,d,n,cut,drop,edges):
    for x,z,width in edges:
        if (x*n)**3<=d*d<=(z*n)**3:
            p=caps(R,end,x,z,width)
            guard.parameters(R,end,p,cut,drop)
            return str(z)
    raise ValueError((R,end,d,n))


def samples(R,end,on,seed,cut,drop,edges,extra):
    onset(R**3,on,seed)
    stats,used=Counter(),Counter()
    for s in range(R,2*end+1):
        d,n=(s**3+3*s*s-2)//2,s*s
        if not R**3<=d<=end**3:continue
        used[config(R,end,d,n,cut,drop,edges)]+=1
        b=F(d+1-n,d)
        p=(n+s)//2
        y,z,w=squared_branch(d,n,p)
        assert y-w*b>0 and (y-w*b)**2==z
        above(d,n,b)
        for vals in ((),(F(1,2),),(F(3,2),F(1,3)),(F(1,2),F(7,5),F(1,4))):
            for j in (0,1,2):
                audit_one(R,end,d,n,b,F(1,s+1),vals,F(j,2*s),stats,guard=guard)
        print('PASS anchor switch',d,n,dict(stats),flush=True)
    d=R**3
    for n in (on,*extra):
        used[config(R,end,d,n,cut,drop,edges)]+=1
        b,p=envelope_upper(d,n)
        p0=seed if n==on else p
        for j in (-2,-1,1,2):
            t0=F(p0,d*b+p0)+F(j,5*d)
            for vals in ((),(F(23,20),),(F(17,20),),(F(27,20),F(2,3))):
                audit_one(R,end,d,n,b,t0,vals,F(1,10**7),stats,guard=guard)
        print('PASS anchor envelope',d,n,p,dict(stats),flush=True)
    assert len(used)==len(edges) and stats['small']>0
    print('PASS anchor totals',dict(stats),used,flush=True)


def run12():
    zs=list(map(Q,['0','.24','.425','.57','.64','.695','.728']))
    edges=[(x,z,Q('.03') if x<Q('.64') else Q('.018') if x<Q('.695') else Q('.012'))
           for x,z in zip(zs,zs[1:])]
    samples(12,15,202,108,Q('.156'),Q('.29'),edges,[216,240,288,432,720])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    run12()
