"""Check the high-label induction independently of its discovery routine.

Uses exact fractions for every containment and selected full right-hand
sides. The complete check of certificate weights is in replay_table.py.
"""
from fractions import Fraction as F
from collections import Counter
from math import comb
from itertools import combinations_with_replacement as multisets
import json,gzip
import graded, nested, universal
from certificate import path, node, exact_pair, required
from sparse_replay import IntegerTarget, choices, fields, entries, clear


def corners(g):
    # Intersect adjacent supporting lines by slope and intercept.
    assert g[0]==0 and all(x<y<F(1,2) for x,y in zip(g,g[1:]))
    tangents=[(1/(1-2*x)**2,-2*x*x/(1-2*x)**2)for x in g]
    ans=[(F(0),F(0))]
    for (s,a),(t,b) in zip(tangents,tangents[1:]):
        v=(a-b)/(t-s)
        ans.append((v,s*v+a))
    ans.append(node(g[-1]))
    return tuple(ans)


def check_args(n,b,codec,H,v,r,args,read=None):
    prof=tuple(v)+(node((1-b)/(1-b/n)),)*(H-len(r))
    A,f,N=universal.target(prof,r,b,n)
    k,l,y=args
    assert N==choices(k+(n,)*len(l),n)[-1]
    assert len(A[0])==N+len(fields(k,l)[1])
    assert [F(q,y[0]) for q in y]==f
    for i in sorted({0,N//2,N-1}|set(range(N,len(A[0])))):
        col=dict(entries(k,l,n,i))
        assert all(col.get(j,0)==row[i] for j,row in enumerate(A))
    if read is not None:exact_pair(A,f,N,read)


def tests():
    total=trials=patterns=0
    for n,d in sorted(set(graded.REG)|set(graded.EDGES)):
        prev=None
        expect=2
        if (n,d) in graded.REG:
            key,dim,budget,base,low,_=graded.regular_spec(n,d)
            assert (dim,budget)==(d,n) and base==F(d+1-n,d)
            assert low[-1]==F(n,d+1) and key in graded.keys(n,d)
            assert tuple(universal.hull(low))==corners(low)
            assert len(list(graded.one_active(d,low,positive=True)))==comb(d+len(low)-1,d)
        else:
            key,base,edge,boxes=nested.specs(n,d)
            outer=boxes[0][0]
            if key+'_outer' not in graded.keys(n,d):
                assert set(edge)<=set(outer)
                for x,z in corners(outer):
                    assert z<=x/(1-2*edge[-1])
                    assert all(z>=(x-2*t*t)/(1-2*t)**2 for t in edge)
            else:
                assert not set(edge)<=set(outer)
            assert key+'_face' not in graded.keys(n,d)
            for j in range(len(boxes)):assert key+'_level'+str(j) in graded.keys(n,d)
        for name,a,u,b,g in graded.groups(n,d):
            assert a==expect and b==base and a<=u<=d+1
            expect=u+1
            v=corners(g)
            assert v==tuple(universal.hull(g))
            assert v[1][0]==v[1][1]>0 and v[-1][0]==(1-b)/(1-b/n)
            if prev:
                assert prev[-1]==g[-1] and set(g)<=set(prev)
                for x,z in corners(prev):
                    assert z<=x/(1-2*g[-1])
                    assert all(z>=(x-2*t*t)/(1-2*t)**2 for t in g)
            prev=g
            count=Counter(H for H,x in graded.patterns(d,a,u,g))
            assert count=={H:comb(d+1-H+len(v)-3,d+1-H)for H in range(a,u+1)}
            patterns+=sum(count.values())
            codec=IntegerTarget(n,b,v)
            for H in sorted({a,u,(a+u)//2}):
                for x in (v[1],v[-2]):
                    small=(x,)*(d+1-H)
                    problems=list(graded.problems(codec,H,small,5))
                    assert [r for r,_ in problems]==[(2,)]+list(required(H,5))
                    assert {tuple(sorted(r)) if len(r)>1 else (5,) for r,_ in problems}=={
                        r for l in range(1,min(5,H)+1)
                        for r in multisets(range(1,6),l) if sum(r)==5}
                    for r,args in problems:
                        check_args(n,b,codec,H,small,r,args)
                        trials+=1
            total+=1
        assert expect==d+2
        universal.basic.cache_clear()
        clear()
    print('PASS graded ranges, tangents, profiles and rational systems',total,patterns,trials,flush=True)


def fraction_replay(n,d):
    """Original full rational systems, independent enumeration of all high profiles."""
    total=atoms=0
    for name,a,u,b,g in graded.groups(n,d):
        with gzip.open(path(name),'rb') as f:
            for H in reversed(range(a,u+1)):
                for v in multisets(corners(g)[1:-1],d+1-H):
                    D=json.loads(f.readline())
                    assert type(D)==int and 2<=D<=512
                    for r in [(2,),*required(H,D)]:
                        prof=v+(node(g[-1]),)*(H-len(r))
                        atoms+=exact_pair(*universal.target(prof,r,b,n),f)
                        total+=1
            assert not f.read()
        universal.basic.cache_clear()
    print('PASS original high systems',n,d,total,atoms,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    import sys
    tests()
    for item in sys.argv[1:]:fraction_replay(*map(int,item.split('/')))
