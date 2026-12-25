"""An inner single-prototype law for an unrestricted conditional candidate set."""
from fractions import Fraction as F
from math import ceil
from collections import Counter
from functools import lru_cache
import sys
from finite_bridge_single import (integer,check,produce,parameters)
from finite_bridge_single_guard import fraction,lift


def ceiling(t,u,y,M):
    assert 0<t<y<=u<F(1,2)
    p=fraction(t,u,y)
    assert 0<p<=1
    return ceil(1+(M-1)*p)


def verify(rec,M,y,cert,stats=None):
    u,M2,blocks=cert
    M2=integer(M2)
    t=rec[5]
    assert rec[1]<M2<=M<rec[0]
    assert len(blocks)>=ceiling(t,u,y,M2)
    check(rec,cert,stats)
    if stats is not None:
        stats['nested']+=1
        stats['nested_high_counts']+=len(blocks)
    return parameters(*rec[:5])[0]


@lru_cache(maxsize=2048)
def levels(rec,u,M,limit):
    from finite_bridge_single_scan import run
    d,n=rec[:2]
    return run(d,n,float(u),M-n,limit=limit,cut=float(rec[5]))


def search(rec,M,y,quick=False,flexible=False,hard=False):
    d,n,h,H,m,t,tool=rec
    # Endpoints u need not equal y. The prototype circle is chosen
    # so that all marks on [t,y] have small success probabilities.
    assert t<y
    steps=(40,37,35,39,33,43,46,41,38,36,34,32,44,42,45,47,49,52,55,31,58,28,61,25,64,22,67,19,70)
    if flexible:steps=tuple(dict.fromkeys((45,48,51,43,54,40,57,37,35,60,*steps)))
    if hard:
        assert flexible
        steps=tuple(dict.fromkeys((38,39,40,41,42,37,43,36,35,44,34,45,33,46,32,47,31,48,*steps)))
    for step in steps:
        u=t+F(step,1000)
        if u<y or u>=F(1,2) or (u-t)**2>=t*t*(1-2*u):continue
        opts=dict.fromkeys((M,*(min(M,n+round(n*f)) for f in (.55,.48,.62,.42,.36)),
                            *range(M-1,max(n+5,M-9),-1)))
        if hard:opts=dict.fromkeys((*[min(M,n+i) for i in [17,14,19,12,16,13,18,15,11,20,10]],*opts))
        for M2 in opts:
            K=ceiling(t,u,y,M2)
            if K>=n or K>=M2-1:continue
            if not flexible and levels(rec,u,M2,K)<K:continue
            if flexible:
                from finite_bridge_single import flexparts
                from finite_bridge_single_scan import params
                info=params(rec,float(u),M2-n)
                if not info or not flexparts(info,1,float(u),hard):continue
                if not flexparts(info,K,float(u),hard):continue
            if quick:return step,M2,K
            data=tuple(produce(rec,M2,u,K,flexible=flexible,hard=hard))
            if len(data)<K:continue
            result=u,F(M2),data
            verify(rec,M,y,result)
            verify(rec,M,y,result,Counter())
            return result
    return None


if __name__=='__main__':
    from finite_bridge_single_scan import source
    for item in sys.argv[1:]:
        d,n,M=map(int,item.split(','))
        rec=source(d,n)
        for step in (10,7,14,17,4):
            res=search(rec,M,rec[5]+F(step,1000),True)
            print(d,n,M,step,res,flush=True)
