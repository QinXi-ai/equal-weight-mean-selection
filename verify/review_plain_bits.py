"""Check the cumulative-mass simplices by packing all fractional ranks.

Order of bits: a block corresponds to one score unit [j,j+1], its entries
to the permutations of the fractional parts. Only exact integers are used.
"""
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,permutations
from math import comb,gcd
from sys import argv

from review_plain import lift,union


def check(N=11,U0=7,U1=10000,l=0,h=1500,J=6,k=1,groups=3,dynamic=1,quiet=False,
          cuts=None,requested=None,project=False,anchors=None,wanted=None):
    assert __debug__ and all(type(v) is int for v in (N,U0,U1,l,h,J,k,groups))
    assert requested is None or project
    assert wanted is None or anchors is not None
    assert min(N,J,k,groups,U0,U1)>=1 and 0<=l<h and 1<=J<=7
    if cuts is None:
        d=gcd(J*l,h-l,U1*J*k)
        c=tuple((J*l+(h-l)*j)//d for j in range(J+1))
        B=U1*J*k//d
    else:
        assert len(cuts)==J+1 and cuts[0]==l and cuts[-1]==h
        assert all(type(v) is int and v%125==0 for v in cuts) and U1%125==0
        c=tuple(v//125 for v in cuts)
        d=125*J
        B=U1*k//125
    assert all(x<y for x,y in zip(c,c[1:]))
    L=N+U0
    ranks=tuple((0,)+p for p in permutations(range(1,J+1)))
    size=len(ranks)
    full=(1<<size)-1
    parts=[(0,)+v+(J,) for n in range(min(groups,J),0,-1)
           for v in combinations(range(1,J),n-1)]
    parts.sort(key=lambda p:(len(p)>4,sum((v-u)**2 for u,v in zip(p,p[1:]))))
    shifts={}
    for j,r in enumerate(ranks):
        lower=sum(c[i]-c[i-1] for i in range(1,J) if r[i]>r[-1])
        upper=sum(c[i+1]-c[i] for i in range(1,J) if r[i]>r[-1])
        shifts[lower,upper]=shifts.get((lower,upper),0)|(1<<j)
    comparisons={}
    for cut in parts:
        masks={}
        for j,r in enumerate(ranks):
            delta=tuple(int(r[b]>r[a]) for a,b in zip(cut,cut[1:]))
            masks[delta]=masks.get(delta,0)|(1<<j)
        comparisons[cut]=tuple(masks.items())

    if anchors is not None:
        assert project and cuts is not None and requested is None
        assert anchors[0]==l and anchors[-1]==h and tuple(sorted(set(anchors)))==anchors
        keep=tuple(cuts.index(x) for x in anchors[1:])
        patterns=list(permutations(range(1,len(anchors))))
        images=[]
        preimages=[0]*len(patterns)
        for j,r in enumerate(ranks):
            common=tuple(r[i] for i in keep)
            sortedvals=sorted(common)
            index=patterns.index(tuple(1+sortedvals.index(a) for a in common))
            images.append(index)
            preimages[index]|=1<<j
        assert sum(preimages)==full

        @lru_cache(20000)
        def compress(bits):
            return bits if anchors==cuts else sum(1<<i for i,m in enumerate(preimages) if m&bits)

        @lru_cache(None)
        def expand(bits):
            return bits if anchors==cuts else sum(m for i,m in enumerate(preimages) if (bits>>i)&1)

    @lru_cache(None)
    def valid(ties):
        return sum(1<<j for j,r in enumerate(ranks)
                   if all(not same or r[i]<r[i+1] for i,same in enumerate(ties,1)))

    total=profiles=lookups=adaptive=0
    uncovered={}
    for t in range(1,N*k+1):
        if requested is not None and t not in requested:
            continue
        if wanted is not None and not any(z[-1]==t-1 for z in wanted):
            continue
        width=t*c[-1]
        repeat=((1<<(size*width))-1)//full

        def mask(a,b):
            a,b=max(0,a),min(width,b)
            return ((1<<(size*b))-(1<<(size*a))) if a<b else 0

        @lru_cache(1800)
        def target(low,high):
            out=0
            for (a,b),rank in shifts.items():
                out|=(rank*repeat)&mask(low-a,high-b)
            return out

        @lru_cache(None)
        def filt(ties):
            return valid(ties)*repeat

        @lru_cache(None)
        def adapt(rows,root=False):
            if not rows:
                return tuple(((-B,B),) if t-k*U0<=k*q<=t-1+k*U0 else ()
                             for q in range(L+1))
            high=0 if root else L
            current=[() for _ in range(high+1)]
            for s,(i,a,b) in enumerate(rows):
                rest=rows[:s]+rows[s+1:]
                z=lift(i,k,c[a]*k,c[b]*k,adapt(rest),high)
                for j,row in enumerate(z):
                    current[j]=union(current[j]+row)
            return tuple(current)

        @lru_cache(None)
        def interval_set(rows):
            nonlocal lookups
            lookups+=1
            return adapt(rows,True)[0]

        @lru_cache(4800)
        def available(cut,bases):
            out=0
            for delta,allowed in comparisons[cut]:
                indices=tuple(b-a+e for a,b,e in zip(bases,bases[1:],delta))
                if min(indices)<1:
                    continue
                assert t<=sum(indices)<=t+len(indices)-1
                windows=interval_set(tuple(zip(indices,cut,cut[1:])))
                words=allowed*repeat
                for a,b in windows:
                    out|=words&mask(a,b)
            return out

        @lru_cache(36000)
        def branch(choices,root):
            if not choices:
                return adapt(())
            if len(choices)==1:
                return adapt(choices,root)
            high=0 if root else L
            windows=[() for _ in range(high+1)]
            for i,a,b in choices:
                rest=tuple(z for z in choices if z[1]>=b or z[2]<=a)
                result=lift(i,k,c[a]*k,c[b]*k,branch(rest,False),high)
                for j,row in enumerate(result):
                    windows[j]=union(windows[j]+row)
            return tuple(windows)

        chosen=set(range(width)) if requested is None else set(requested[t])
        assert all(type(x) is int and 0<=x<width for x in chosen)
        select=sum(mask(j,j+1) for j in chosen)
        bad=set()
        before=profiles
        prev=adaptive
        for seq in combinations_with_replacement(range(t),J-1):
            bases=(0,)+seq+(t-1,)
            ties=tuple(x==y for x,y in zip(bases[1:],bases[2:]))
            total+=1
            profiles+=valid(ties).bit_count()
            if anchors is not None:
                code=tuple(bases[j] for j in keep)
                if wanted is not None and code not in wanted:
                    continue
            low=c[J-1]*(t-1)-sum((c[i]-c[i-1])*v for i,v in enumerate(seq,1))
            high=c[J]*t-sum((c[i+1]-c[i])*v for i,v in enumerate(seq,1))
            todo=target(low,high)&filt(ties)&select
            if anchors is not None and todo:
                seen=uncovered.get(code,{})
                if wanted is not None:
                    todo&=sum(expand(m&~seen.get(j,0))<<(j*size) for j,m in wanted[code].items())
                else:
                    todo&=~sum(expand(m)<<(j*size) for j,m in seen.items())
            if not todo:
                continue
            for cut in parts:
                todo&=~available(cut,tuple(bases[j] for j in cut))
                if not todo:
                    break
            while todo:
                score,r=divmod((todo&-todo).bit_length()-1,size)
                if anchors is not None and not dynamic:
                    bits=compress((todo>>(score*size))&full)
                    block=uncovered.setdefault(code,{})
                    block[score]=block.get(score,0)|bits
                    todo&=~mask(score,score+1)
                    continue
                x=tuple(b*(J+1)+j for b,j in zip(bases,ranks[r]))
                if dynamic:
                    choices=tuple(((x[b]-x[a]+J)//(J+1),a,b)
                                  for a in range(J) for b in range(a+1,J+1))
                    allok=branch(choices,True)[0]
                    okmask=0
                    for a,b in allok:
                        okmask|=mask(a,b)
                    word=repeat<<r
                    if not (todo&word&~okmask):
                        todo&=~word
                        adaptive+=1
                        continue
                    score=((todo&word&~okmask)&-(todo&word&~okmask)).bit_length()-1
                    score//=size
                if project:
                    if anchors is not None:
                        bit=1<<images[r]
                        block=uncovered.setdefault(code,{})
                        block[score]=block.get(score,0)|bit
                        todo&=~(preimages[images[r]]<<(score*size))
                        continue
                    bad.add(score)
                    select&=~mask(score,score+1)
                    todo&=select
                    continue
                if not quiet:
                    print('uncovered',N,U0,U1,'J',J,'k',k,'t',t,'x',x,
                          'first cell',score,'unit',d,'scale',10000*J*k,
                          'profiles',profiles,'flex',adaptive,flush=True)
                return False
        assert profiles-before==t**J-(t-1)**J
        if bad:
            uncovered[t]=sorted(bad)
        if not quiet and adaptive>prev:
            print('stage',t,'profiles',profiles,'flex',adaptive,'windows',lookups,flush=True)
        for fun in (filt,target,adapt,interval_set,available,branch):
            fun.cache_clear()
    if requested is None and wanted is None:
        assert total==comb(N*k+J-1,J) and profiles==(N*k)**J
    if project:
        if not quiet:
            if anchors is not None:
                print('projection','cuts',c,'base boxes',len(uncovered),
                      'bad',sum(v.bit_count() for a in uncovered.values() for v in a.values()),
                      'windows',lookups,'flex',adaptive,flush=True)
            else:
                print('projection','cuts',c,'scale',10000*J*k//d,'bad',uncovered,flush=True)
        return uncovered
    if not quiet:
        print('PASS','N',N,'s0',U0,'s1',U1,'range',l,h,'J',J,'k',k,'groups',groups,
              'bases',total,'profiles',profiles,'windows',lookups,'flex',adaptive,flush=True)
    return True


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert check(*map(int,argv[1:]))
