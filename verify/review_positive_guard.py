"""A two-bin interval certificate for positive exception kernels.

Original g coefficients and the score budget are scaled by 10000, while
count means are scaled by k. Every inequality is over rational inputs.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from sys import argv

from review_prefix_activation import supports
from review_prefix_verify import replay


W=10000
root=Path(__file__).parent


@lru_cache(None)
def prefix_rows():
    result=[]
    for i in (1,2,3,4):
        result.extend(replay(root/f'review_prefix_witness_v{i}.jsonl'))
    return result


def union(rows):
    out=[]
    for a,b in sorted(rows):
        if a>b:
            continue
        if out and out[-1][1]>=a:
            out[-1]=(out[-1][0],max(out[-1][1],b))
        else:
            out.append((a,b))
    return tuple(out)


def meet(x,y):
    return union((max(a,c),min(b,d)) for a,b in x for c,d in y
                 if a<=d and c<=b)


def lift(i,k,rows):
    # Intersect over all possible integer results of one chosen count law,
    # then take the union over the available count laws.
    out=[]
    for a,b in supports(i,k):
        if b>=len(rows):
            continue
        cur=rows[a]
        for j in range(a+1,b+1):
            if not cur:
                break
            cur=meet(cur,rows[j])
        out.extend(cur)
    return union(out)


def chromatic(n):
    return 0 if n<2 else n-int(n%2==0)


def load(beta,h,g,L,H):
    h,g=F(h,W),F(g,W)
    kk=(beta+g*h)/((1-g)*(1-h))
    kg=(beta+g*g)/(1-g)**2
    return chromatic(L)*kk+chromatic(H)*(kg-kk)


def policies(L):
    # (upper count, lower count, upper normalized score, lower score)
    opts=set()
    for length,u,l,_ in prefix_rows():
        if length>=L:
            opts.update(((u,l,u,l),(l,u,l,u)))
    assert opts
    return tuple(sorted(p for p in opts if not any(
        p!=q and all(x<=y for x,y in zip(q,p)) for q in opts)))


def terminal(lo,hi,H,L,h,g,k,U0,U1,options):
    # Windows for the unnormalized score activation error.  All bounds are
    # doubled to avoid the 1/2 from postactivation fair thinning.
    windows=[]
    for T in range(H,L+1):
        left=T*k-hi
        right=T*k-lo
        windows.append(union(((-U1+l*h+H*(g-h))*k,
                              ( U1-u*h-H*(g-h))*k)
                             for a,b,u,l in options
                             if left>=k*(b-U0) and right<=k*(U0-a)))
    return windows


def ordered(i,j,k,a,b,c,d,windows):
    # First bin [a,b] and second bin [c,d].  Retain only laws with
    # outcomes inside the displayed finite range.
    L=len(windows)-1
    n1=min(L,2*((i+k-1)//k)+4)
    n2=min(L,2*((j+k-1)//k)+4)
    top=[]
    for x in range(n1+1):
        row=[]
        for y in range(1+min(L-x,n2)):
            row.append(union((k*(b*x+d*y)-v,k*(a*x+c*y)-u)
                             for u,v in windows[x+y]))
        top.append(lift(j,k,row))
    return lift(i,k,top)


def check(k=1,U0=20,U1=20000,N=30,NH=F('1.2'),l=498,h=940,g=1640,
          beta=F('.00204'),L=42,cuts=((710,13000),(750,None)),
          opts=None,quiet=False):
    """N and NH bound twice the total and high-label means."""
    assert __debug__ and k>=1 and 0<=l<=h<=g<W
    assert 0<NH<=N and type(beta) is F and cuts[-1][1] is None
    assert all(type(x) is int for x in (k,U0,U1,N,l,h,g,L))
    assert 0<beta and all(l<=x<=h for x,_ in cuts)
    Hmax=int(-((-NH)//1))+1
    cost=load(beta,h,g,L,Hmax)
    assert 0<cost<=1
    if opts is None:
        assert 2*l>=h
        opts=policies(L)
    assert opts
    stats=[0,0,0,0]
    lower=-10**12
    for t,stop in cuts:
        upper=stop if stop is not None else 10**12
        assert lower<upper
        for H in range(Hmax+1):
            mn=max(0,H-2)*k
            cap=N*k-mn
            cache={}
            for i in range(1,cap+1):
                for j in range(1,min(cap,cap+1-i)+1):
                    stats[0]+=1
                    # At zero use bin 1. Otherwise i=ceil(k*mu_1).
                    lo=i+j-2
                    hi=i+j
                    mx=min(k*NH,N*k-lo)
                    a=max(lower*k,l*(i-1)+t*(j-1)+mn*h-H*g*k)
                    b=min(upper*k,t*i+h*j+mx*g-H*h*k)
                    if a>b:
                        stats[1]+=1
                        continue
                    if hi not in cache:
                        cache[hi]=terminal(lo+mn,min(N*k,hi+mx),H,L,h,g,k,
                                           U0,U1,opts)
                    win=cache[hi]
                    solved=ordered(i,j,k,l,t,t,h,win)
                    if any(c<=a and b<=d for c,d in solved):
                        continue
                    stats[2]+=1
                    solved=union(solved+ordered(j,i,k,t,h,l,t,win))
                    if not any(c<=a and b<=d for c,d in solved):
                        stats[3]+=1
                        if not quiet and stats[3]<=5:
                            print('uncovered',t,H,i,j,k,(a,b),solved,flush=True)
        lower=upper
    if not quiet:
        print('PASS' if not stats[-1] else 'OPEN','positive',N,NH,l,h,g,
              'k',k,'L',L,'charged',cost,'per million',-int((-cost*10**6)//1),
              's0',F(U0,2),'s1',F(U1,2*W),'cuts',cuts,'boxes',stats,
              'policies',opts,flush=True)
    return stats


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert not check(*map(int,argv[1:]))[-1]
