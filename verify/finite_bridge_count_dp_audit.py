"""Independent integer-cap checks for the packed counting certificates."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil
import sys

from finite_bridge_count_dp import (UNIT, budget, costs, minimize, partitions, target)
from finite_bridge_single import integer, read
from finite_bridge_single_audit import law, fraction, upper


def brute(values, need):
    # Enumerate every weak composition, without using the cost recurrence.
    best=None
    for q in combinations_with_replacement(range(len(values)),need):
        cost=sum(row[q.count(i)] for i,row in enumerate(values))
        if best is None or cost<best:best=cost
    return best


def sizes(p, need):
    hit=[0]
    s=0
    while len(hit)<=need:
        s+=1
        if ceil(1+(s-1)*p)>=len(hit):hit.append(s)
    return hit


def audit(t,u,d,m,k,stats):
    limit=target(d,m,k)
    for size in range(d+1):
        assert (size<=limit)==(upper(d,m,size)<=k)
    layouts=list(partitions(t,u))
    points=set()
    available={}
    for layout in layouts:
        prev=F(0)
        for l,p in layout:
            assert t<=l<=u and fraction(t,u,l)<=prev<p<=1
            prev=p
            points.add(l)
            if p not in available:
                available[p]=sizes(p,limit+1)
                assert tuple(available[p])==costs(p,limit+1)
                for s in range(1,d+1):
                    assert max(law(s,p))==ceil(1+(s-1)*p)
                    stats['group laws']+=1
        assert prev==1
        need=min(6,limit+1)
        rows=[(i**2+5,p) for i,(_,p) in enumerate(layout)]
        exact=brute([[v*s for s in available[p]] for v,p in rows],need)
        assert exact==minimize(rows,need)
        stats['small enumerations']+=1
    for need in (limit,limit+1):
        if need==0:continue
        for i,(A,B,C,bound) in enumerate(budget(t,u,need),1):
            a=t*i/32
            assert 0<a<t
            assert F(A,UNIT)>=(1-2*a)**2
            assert F(B,UNIT)>=-2*a*(1-a) and B<=0
            assert F(C,UNIT)>=a*a
            prices={l:int((l-a)**2*UNIT/(1-2*l)) for l in points}
            values={}
            # Forward update on all marked counts. Costs are obtained by
            # direct enumeration of eligible group sizes, without inversion.
            for layout in layouts:
                candidates={0:0}
                for l,p in layout:
                    if (l,p) not in values:
                        values[l,p]=[s*prices[l] for s in available[p]]
                    new={}
                    for q,cost in candidates.items():
                        for j in range(need-q+1):
                            total=cost+values[l,p][j]
                            if q+j not in new or new[q+j]>total:new[q+j]=total
                    candidates=new
                if candidates[need]==bound:break
            else:raise AssertionError('missing layout')
            stats['valid bounds']+=1
    stats['cells']+=1


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    stats=Counter()
    for batch in sys.argv[1:]:
        assert batch.startswith(('pairk','pairv','pairb'))
        for rec,joint,proof,boxes in read(batch):
            t,u,z,m,ext,blocks=proof
            audit(t,u,rec[0],integer(m),len(blocks),stats)
    assert stats['cells']>0
    print('PASS packed count enumeration',dict(stats))
