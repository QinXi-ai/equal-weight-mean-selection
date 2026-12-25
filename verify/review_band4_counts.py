"""Restrict the precision inequality to each feasible integer count."""
from collections import Counter
from sys import argv
from anchor_rational import F,hi
import review_band4_active as base
import review_band5_clique as pivot

g=pivot.g
stats=Counter()
raw=pivot.clique


def rows(la,high,k,P,Tp):
    assert 0<la<=high and P>0
    if Tp<P:return
    top=int((high*Tp)//1)
    for j in range(int(k),top+1):
        l=max(la,F(j)/Tp)
        r=min(high,F(j)/P)
        if l<=r:yield F(j),l,r


def split(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,*args):
    ans=raw(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0,cold,*args)
    if ans<=1:return ans
    Tp=g.tup-g.U*m0
    assert k>=3 and int(k)==k
    stats['tried']+=1
    part=F(0)
    for j,l,r in rows(la,high,k,P,Tp):
        stats['counts']+=1
        xn=min(X,hi(X*r/high))
        assert cold[3]>=j
        row=cold[:3]+(j,)
        bound=raw(l,r,j,R,E,xn,m0,P,GL,G,z,B1,y0,row,*args)
        if bound>1:return ans
        part=max(part,bound)
    stats['success']+=1
    return part


def run(*args):
    assert pivot.clique is raw
    try:
        pivot.clique=split
        print('integer count restriction',flush=True)
        return base.run(*args)
    finally:
        pivot.clique=raw
        print('integer count checks',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
