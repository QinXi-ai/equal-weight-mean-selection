"""Two simultaneous deviations for arbitrary pairwise independent marginals.

Use the integer support lemma of REVIEW_POSITIVE_ZH.md section 1.
Every quantity in the decision procedure is integral. Score grid is 1/10000.
Extra dependency beyond the standard library: none.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import comb
from sys import argv


@lru_cache(None)
def supports(i,k):
    assert type(i) is int and type(k) is int and min(i,k)>=1
    out=[(0,(i+k-1)//k+1)]
    for a in range(1,(i-1-k)//k+1):
        L=i-1-a*k
        for b in range((i+k-1)//k+1,2*((i+k-1)//k)+5):
            U=b*k-i
            assert min(L,U)>=k
            if max(L,U)<2*k:
                continue
            D=min(L*(U+1)-(i-1)*k,(L+1)*U-i*k)
            if D>=0 and D*(L-k)*(b-a)>=a*(U+1)*k*k:
                out.append((a,b))
                break
    return tuple(out)


def union(intervals):
    out=[]
    for a,b in sorted(intervals):
        if a>b:
            continue
        if out and out[-1][1]>=a:
            out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:
            out.append((a,b))
    return tuple(out)


def lift(i,k,a,b,prev,limit):
    """Translation by an interval [a*x,b*x] represents all subsets of size x."""
    out=[]
    for j in range(limit+1):
        choices=[]
        for u,v in supports(i,k):
            if j+v>=len(prev):
                continue
            cur=tuple((left+u*b,right+u*a) for left,right in prev[j+u]
                      if left+u*b<=right+u*a)
            for x in range(u+1,v+1):
                if not cur:
                    break
                cur=union((max(lo,l+x*b),min(hi,r+x*a))
                          for lo,hi in cur for l,r in prev[j+x])
            choices.extend(cur)
        out.append(union(choices))
    return tuple(out)


def tuples(n,maxsum):
    if not n:
        yield ()
        return
    for i in range(1,maxsum-n+2):
        for rest in tuples(n-1,maxsum-i):
            yield (i,)+rest


def check(N=11,U0=9,U1=11000,l=0,h=1500,J=3,k=1,split=1,merge=0,
          quiet=False,limit=2,cuts=None):
    """All count means <= N, all coefficients in [l,h]/10000.

    Split=1 covers a unit count-mass box at once. Split=2 subdivides
    further by total mass. Cuts, if given, are in the scale of l and h.
    """
    assert __debug__ and all(type(v) is int for v in (N,U0,U1,l,h,J,k,split))
    assert min(k,J,N)>=1 and min(U0,U1)>=0 and split in (1,2) and l<h
    assert merge in (0,1)
    if cuts is None:
        cuts=tuple(J*l+j*(h-l) for j in range(J+1))
    else:
        assert len(cuts)==J+1 and cuts[0]==l and cuts[-1]==h
        assert all(type(v) is int for v in cuts)
        cuts=tuple(J*v for v in cuts)
    a,b=cuts[:-1],cuts[1:]
    assert all(x<y for x,y in zip(a,b))
    B=k*J*U1
    orders=tuple(permutations(range(J)))
    L=N+U0
    total=pieces=failed=0
    solved=[0]*(len(orders)+merge)

    @lru_cache(12000)
    def tail(lo,hi,items):
        if not items:
            return tuple(((-B,B),) if hi-k*U0<=k*t<=lo+k*U0 else ()
                         for t in range(L+1))
        (j,i),*rest=items
        return lift(i,k,a[j]*k,b[j]*k,tail(lo,hi,tuple(rest)),L)

    @lru_cache(12000)
    def adapt(lo,hi,items):
        if len(items)<2:
            return tail(lo,hi,items)
        limit=0 if len(items)==J else L
        sols=[() for _ in range(limit+1)]
        for start in range(len(items)):
            for end in range(start+1,len(items)+1):
                rest=items[:start]+items[end:]
                sub=items[start:end]
                components=len(sub)
                idx=sum(i for _,i in sub)
                low,high=idx-components,idx
                if len(items)==J:
                    low=max(low,lo-sum(i for _,i in rest))
                    high=min(high,hi-sum(i-1 for _,i in rest))
                last=adapt(lo,hi,rest)
                # Actual merged means determine which of these unit cells is
                # used. Include zero in the first cell on the positive axis.
                cur=None
                for i in range(max(1,min(low+1,high)),max(1,high)+1):
                    row=lift(i,k,a[sub[0][0]]*k,b[sub[-1][0]]*k,last,limit)
                    if cur is None:
                        cur=row
                    else:
                        cur=tuple(union((max(x,u),min(y,v)) for x,y in A for u,v in B)
                                  for A,B in zip(cur,row))
                if cur is None:
                    continue
                for j,z in enumerate(cur):
                    sols[j]=union(sols[j]+z)
        return tuple(sols)

    for bins in tuples(J,N*k+J-1):
        total+=1
        m=sum(bins)-J
        cap=min(J,N*k-m)
        assert 1<=cap<=J
        for left,right in ([(0,cap)] if split==1 else zip(range(cap),range(1,cap+1))):
            pieces+=1
            lo,hi=m+left,m+right
            # For fractional parts 0 <= t_j <= 1, left <= sum t_j <= right,
            # a linear minimum uses the cheapest coefficients first.
            ylo=sum((i-1)*v for i,v in zip(bins,a))
            ylo+=min(sum(a[:j]) for j in range(left,right+1))
            yhi=sum((i-1)*v for i,v in zip(bins,b))
            yhi+=max(sum(b[J-j:]) for j in range(left,right+1))
            assert ylo<=yhi
            got=()
            for pos,order in enumerate(orders):
                j=order[0]
                prev=tail(lo,hi,tuple((t,bins[t]) for t in order[1:]))
                start=lift(bins[j],k,k*a[j],k*b[j],prev,0)[0]
                got=union(got+start)
                if any(u<=ylo and yhi<=v for u,v in got):
                    solved[pos]+=1
                    break
            else:
                if merge:
                    merged=adapt(lo,hi,tuple(enumerate(bins)))[0]
                    got=union(got+merged)
                    if any(u<=ylo and yhi<=v for u,v in got):
                        solved[-1]+=1
                        continue
                failed+=1
                if not quiet and failed<=3:
                    print("uncovered",bins,(lo,hi),(ylo,yhi),got,flush=True)
                if failed>=limit:
                    tail.cache_clear()
                    adapt.cache_clear()
                    return False
    tail.cache_clear()
    adapt.cache_clear()
    assert total==comb(N*k+J-1,J) and pieces==sum(solved)+failed
    if not quiet:
        print('PASS' if not failed else 'OPEN','N',N,'s0',U0,'s1',F(U1,10000),
              'cuts',' '.join(str(F(v,J*10000)) for v in cuts),'k',k,'split',split,
              'merge',merge,'boxes',total,'pieces',pieces,'orders',solved,'failed',failed,flush=True)
    return not failed


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert check(*map(int,argv[1:]))
