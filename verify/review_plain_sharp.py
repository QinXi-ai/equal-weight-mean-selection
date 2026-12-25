"""Local mass and score subdivisions with the sharp integer support test.

All computations are integer. The only effect of activate() is on the
imported in-process support function used by review_plain.lift().
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations,permutations
from sys import argv

import review_plain
from review_plain import lift,union
from review_plain_bits import check as initial
from review_plain_refine import cellmask,index,envelope,children


@lru_cache(None)
def sharp(i,k):
    assert type(i) is int and type(k) is int and min(i,k)>=1
    upper=(i+k-1)//k+1
    rows=[(0,upper)]
    for a in range(1,(i-1-k)//k+1):
        x=i-1-a*k
        assert x>=k
        # Both endpoints of the mass cell must pass the variance test.
        y=max(k,((i-1)*k+x-1)//x-1,(i*k+x)//(x+1))
        b=(i+y+k-1)//k
        y=b*k-i
        assert y>=k and min(x*(y+1)-(i-1)*k,(x+1)*y-i*k)>=0
        rows.append((a,b))
    return tuple(rows)


def activate():
    review_plain.supports=sharp


@lru_cache(None)
def shuffles(n):
    positions=range(1,n+1)
    out=[]
    for p in range(n+1):
        for lower in combinations(positions,p):
            order=lower+tuple(v for v in positions if v not in lower)
            out.append(tuple((int(i>p),r) for i,r in enumerate((0,)+order)))
    assert len(out)==2**n
    return tuple(out)


def bisect(x):
    for cut in shuffles(len(x)-1):
        z=tuple((2*b+cut[r][0],cut[r][1]) for b,r in x)
        assert all(a<b for a,b in zip(z,z[1:]))
        yield z


def scale(mask,factor):
    out=0
    while mask:
        bit=mask&-mask
        j=bit.bit_length()-1
        out|=cellmask(j*factor,(j+1)*factor)
        mask-=bit
    return out


def check(N=11,U0=8,U1=9000,depth=2,fine=1,levels=1,substep=1,limit=1,focus=None,
          progress=1000):
    assert __debug__ and U1%125==0 and min(N,U0,U1,substep)>0
    activate()
    stats=Counter()
    J=6
    orig=tuple(range(0,1501,250))
    L=N+U0
    c=tuple(i//125*substep for i in orig)

    @lru_cache(140000)
    def ordered(k,t,rows,root=False):
        if not rows:
            unit=U1//125*k*substep
            return tuple(((-unit,unit),) if t-k*U0<=k*q<=t-1+k*U0 else ()
                         for q in range(L+1))
        high=0 if root else L
        out=[() for _ in range(high+1)]
        for j,(i,a,b) in enumerate(rows):
            prev=ordered(k,t,rows[:j]+rows[j+1:])
            z=lift(i,k,a*k,b*k,prev,high)
            for q,v in enumerate(z):
                out[q]=union(out[q]+v)
        return tuple(out)

    @lru_cache(200000)
    def windows(k,t,rows):
        stats['windows']+=1
        return sum(cellmask(a,b) for a,b in ordered(k,t,rows,True)[0])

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

    def test(k,c,x,todo,new):
        if not todo:
            return 0
        todo&=envelope(c,x)
        if not todo:
            return 0
        t=x[-1][0]+1
        for p in partitions(c,new):
            rows=tuple((index(x,i,j),c[i],c[j]) for i,j in zip(p,p[1:]))
            todo&=~windows(k,t,rows)
            if not todo:
                break
        return todo

    def walk(k,c,x,todo,level):
        if not level:
            return todo
        stats['visit']+=1
        n=len(x)-1
        weight=lambda i:(c[i+1]-c[i])*((x[i+1][0]-x[i][0])*(n+1)+x[i+1][1]-x[i][1])
        poses=sorted((i for i in range(n) if c[i+1]-c[i]>=2),key=weight,reverse=True)
        for d in range(level):
            for j in poses:
                middle=(c[j]+c[j+1])//2
                cc=c[:j+1]+(middle,)+c[j+1:]
                missed=0
                for xx in children(x,j):
                    stats['knots']+=1
                    unknown=test(k,cc,xx,todo&~missed,j+1)
                    if unknown and d:
                        unknown=walk(k,cc,xx,unknown,d)
                    missed|=unknown
                    if missed==todo:
                        break
                todo=missed
                if not todo:
                    return 0
        return todo

    def visit(k,x,todo,remaining):
        todo=test(k,c,x,todo,None)
        if not todo:
            return True
        stats['residual k='+str(k)]+=1
        todo=walk(k,c,x,todo,depth if k==1 else fine)
        if not todo:
            return True
        if remaining:
            both=scale(todo,2)
            stats['split k='+str(k)]+=1
            for xx in bisect(x):
                stats['halves']+=1
                if not visit(k*2,xx,both,remaining-1):
                    break
            else:
                return True
        if stats['fail']<3:
            print('uncovered',N,U0,U1,k,x,'score index',(todo&-todo).bit_length()-1,
                  'unit',80*k*substep,flush=True)
        return False

    def jobs():
        if focus:
            yield from focus
            return
        ranks=list(permutations(range(1,J+1)))
        residual=initial(N,U0,U1,0,1500,J,1,3,0,cuts=orig,project=True,anchors=orig)
        for b,bycell in residual.items():
            masks={}
            for j,word in bycell.items():
                while word:
                    bit=word&-word
                    r=bit.bit_length()-1
                    masks[r]=masks.get(r,0)|(1<<j)
                    word-=bit
            for r,todo in masks.items():
                yield ((0,0),)+tuple(zip(b,ranks[r])),todo

    for x,todo in jobs():
        stats['initial']+=1
        if not visit(1,x,scale(todo,substep),levels):
            stats['fail']+=1
            if stats['fail']>=limit:
                print('OPEN',dict(stats),flush=True)
                return False
        if progress and not stats['initial']%progress:
            print('stage',dict(stats),flush=True)
    print('PASS' if not stats['fail'] else 'OPEN','N',N,'s0',U0,'s1',U1,'depth',depth,
          'fine',fine,'levels',levels,'substep',substep,dict(stats),flush=True)
    return not stats['fail']


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert check(*map(int,argv[1:]))
