"""Refine only those score simplices left open by the first six-bin pass."""
from collections import Counter
from functools import lru_cache
from itertools import combinations,permutations
from sys import argv
from review_plain import lift,union
from review_plain_bits import check as initial


def cellmask(a,b):
    a=max(0,a)
    return (1<<b)-(1<<a) if a<b else 0


def index(x,i,j):
    return x[j][0]-x[i][0]+int(x[j][1]>x[i][1])


def envelope(c,x):
    """Weights are nonnegative. The lower and upper extremal fractional
    vectors take a single step above or at the rank of the last endpoint.
    """
    b,r=x[-1]
    lo,hi=c[-2]*b,c[-1]*(b+1)
    for i,(base,rank) in enumerate(x[1:-1],1):
        v=base+int(rank>r)
        lo-=(c[i]-c[i-1])*v
        hi-=(c[i+1]-c[i])*v
    assert 0<=lo<hi and all(a<b for a,b in zip(x,x[1:]))
    return cellmask(lo,hi)


def children(x,j):
    """Insert a CDF knot between j and j+1. All existing bases stay
    unchanged and the relative order of all old ranks is preserved."""
    a,r=x[j]
    b,s=x[j+1]
    for base in range(a,b+1):
        for rank in range(1,len(x)+1):
            if (base==a and rank<=r) or (base==b and rank>s):
                continue
            z=tuple((u,v+int(v>=rank)) for u,v in x)
            yield z[:j+1]+((base,rank),)+z[j+1:]


def check(N=11,U0=8,U1=9500,k=1,depth=1,dynamic=0,substep=1,limit=1):
    assert __debug__ and U1%125==0 and min(k,N,U0,U1,substep)>0
    stats=Counter()
    J=6
    cuts=tuple(range(0,1501,250))
    residual=initial(N,U0,U1,0,1500,J,k,3,0,cuts=cuts,project=True,anchors=cuts)
    # Encode score units as 1/(80*k*substep).
    unit=U1//125*k*substep
    L=N+U0
    ranks=list(permutations(range(1,J+1)))
    c=tuple(i//125*substep for i in cuts)
    failed=0
    for t in sorted({a[-1]+1 for a in residual}):
        def terminal():
            return tuple(((-unit,unit),) if t-k*U0<=k*q<=t-1+k*U0 else ()
                         for q in range(L+1))
        base=terminal()

        @lru_cache(64000)
        def ordered(rows,root=False):
            if not rows:
                return base
            high=0 if root else L
            out=[() for _ in range(high+1)]
            for j,(i,a,b) in enumerate(rows):
                prev=ordered(rows[:j]+rows[j+1:])
                z=lift(i,k,a*k,b*k,prev,high)
                for q,v in enumerate(z):
                    out[q]=union(out[q]+v)
            return tuple(out)

        @lru_cache(None)
        def windows(rows):
            stats['windows']+=1
            return sum(cellmask(a,b) for a,b in ordered(rows,True)[0])

        @lru_cache(36000)
        def branch(options,root=False):
            if not options:
                return base
            high=0 if root else L
            out=[() for _ in range(high+1)]
            for i,a,b in options:
                rest=tuple(z for z in options if z[1]>=b or z[2]<=a)
                prev=branch(rest)
                z=lift(i,k,a*k,b*k,prev,high)
                for q,v in enumerate(z):
                    out[q]=union(out[q]+v)
            return tuple(out)

        @lru_cache(None)
        def partitions(c,new):
            ids=range(1,len(c)-1)
            parts=[]
            for h in (2,1,0):
                for sub in combinations(ids,h):
                    if new is None or new in sub:
                        parts.append((0,)+sub+(len(c)-1,))
            parts.sort(key=lambda p:sum((c[j]-c[i])**2 for i,j in zip(p,p[1:])))
            return tuple(parts)

        def test(c,x,todo,new):
            todo&=envelope(c,x)
            if not todo:
                return 0
            for p in partitions(c,new):
                rows=tuple((index(x,i,j),c[i],c[j]) for i,j in zip(p,p[1:]))
                todo&=~windows(rows)
                if not todo:
                    break
            return todo

        def walk(c,x,todo,level):
            stats['visit']+=1
            n=len(x)-1
            if level:
                weight=lambda i:(c[i+1]-c[i])*((x[i+1][0]-x[i][0])*(n+1)+x[i+1][1]-x[i][1])
                poses=sorted((i for i in range(n) if c[i+1]-c[i]>=2),
                             key=weight,reverse=True)
                # Try every one-step refinement before any subtree.
                for d in range(level):
                    for j in poses:
                        middle=(c[j]+c[j+1])//2
                        cc=c[:j+1]+(middle,)+c[j+1:]
                        missed=0
                        for xx in children(x,j):
                            stats['children']+=1
                            unknown=test(cc,xx,todo&~missed,j+1)
                            if unknown and d:
                                unknown=walk(cc,xx,unknown,d)
                            missed|=unknown
                            if missed==todo:
                                break
                        todo=missed
                        if not todo:
                            stats['resolved depth '+str(d+1)]+=1
                            return 0
            if dynamic and n<=dynamic:
                options=tuple((index(x,i,j),c[i],c[j]) for i,j in combinations(range(n+1),2))
                for a,b in branch(options,True)[0]:
                    todo&=~cellmask(a,b)
                if not todo:
                    stats['dynamic']+=1
            return todo

        for b,bycell in residual.items():
            if b[-1]!=t-1:
                continue
            masks={}
            for j,word in bycell.items():
                while word:
                    bit=word&-word
                    r=bit.bit_length()-1
                    masks[r]=masks.get(r,0)|cellmask(j*substep,(j+1)*substep)
                    word-=bit
            for r,todo in masks.items():
                x=((0,0),)+tuple(zip(b,ranks[r]))
                assert todo==test(c,x,todo,None)
                stats['initial']+=1
                todo=walk(c,x,todo,depth)
                if todo:
                    failed+=1
                    if failed<=3:
                        print('uncovered',N,U0,U1,t,x,'score index',
                              (todo&-todo).bit_length()-1,'unit',80*k*substep,flush=True)
                    if failed>=limit:
                        print('OPEN',dict(stats),flush=True)
                        return False
        print('stage',t,dict(stats),flush=True)
        for f in (ordered,windows,branch,partitions):
            f.cache_clear()
    print('PASS' if not failed else 'OPEN','N',N,'s0',U0,'s1',U1,'k',k,'depth',depth,
          'dynamic',dynamic,'substep',substep,'failed',failed,dict(stats),flush=True)
    return not failed


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert check(*map(int,argv[1:]))
