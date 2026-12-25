"""Rational joint bounds for ordered positive-kernel activation.

The count radii are obtained by robust integer inclusion intervals in each
successive bin.  The finite tables are functions of the activation mass only.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from sys import argv

from review_local_mass import ceil,up
from review_positive import prefixes,unit


cases=[
    dict(w='15',wn='.05',lo='.018',hi='.079',g='.164',beta='.00494'),
    dict(w='15',wn='.6',lo='.0498',hi='.094',g='.164',beta='.00204'),
]


@lru_cache(None)
def supports(i,k):
    """Each admissible integer support [a,b] covers (i-1)/k<=mu<=i/k."""
    assert i>=1 and k>=1
    low,high=i-1,i
    # Coordinates below are scaled by k.
    options=[(0,(i+k-1)//k+1)]
    for a in range(1,(low-2*k)//k+1):
        b=(high+k-1)//k+2
        while True:
            l=low-a*k
            u=b*k-high
            assert min(l,u)>=2*k
            d=min(l*(u+1)-low*k,(l+1)*u-high*k)
            if d*(l-k)*(b-a)>=a*(u+1)*k*k:
                break
            b+=1
        options.append((a,b))
    return options


@lru_cache(None)
def radii(i,k):
    # For [a,b] at target radius C, the allowable signed previous bias
    # contains [i/k-a-C, C-b+(i-1)/k].  Enumerate all connected chains.
    chain=[]
    for a,b in supports(i,k):
        L=i-k*a
        U=b*k-i+1
        chain.append((2*L,2*U,L+U,L+U+k))
    return chain


def step(i,k,prev):
    """prev and answer use the integer grid 1/(2k)."""
    if i==0:
        return prev
    c=None
    best=10**9
    for l,u,one,gap in radii(i,k):
        x=max(prev+u,one)
        c=x if c is None else min(x,max(c,gap))
        best=min(best,max(c,prev+l))
    return best


@lru_cache(None)
def grid(k,cap,j,prior=2):
    """Worst prefix discrepancy using j successive count applications."""
    states=[2*k*prior]*(cap+1)
    allrows=[]
    for _ in range(j):
        new=[states[0]]
        for total in range(1,cap+1):
            # Empty bins included.  Nonempty mass has index ceil(k*mu).
            new.append(max(new[-1],states[total],
                           max(step(i,k,states[total-i]) for i in range(1,total+1))))
        states=new
        allrows.append(tuple(states))
    return tuple(allrows)


def lookup(t,k,j,prior=2,cap=32):
    """t is the combined mean of all bins except the separate high class."""
    assert 0<=t<=cap and j>=1
    # sum ceil(k*mu_i) <= ceil(k*sum mu_i)+j-1
    table=grid(k,cap*k+j,j,prior)
    i=int(-((-k*t)//1))
    return tuple(F(row[i+h],2*k) for h,row in enumerate(table))


def edge(beta,g,x):
    return (beta+g*x)/((1-g)*(1-x))


def ordered(w,wn,lo,hi,g,beta,k=4,j=2):
    """Shifted grid of j widths and up to j+1 actual bins."""
    assert 0<=lo<=hi<=g<1 and 0<=wn<=w and 2*wn<2
    assert j>=1
    Lh=int(-((-2*wn)//1))+1 if wn else 0
    B=lookup(2*w,k,j+1,2 if wn else 0)
    L=int((2*w+B[-1])//1)
    h=prefixes(L)
    # Upper and lower endpoint lists are convex in the grid shift.
    delta=(hi-lo)/j
    # Difference between neighboring endpoints <= delta.  The first
    # increment, not necessarily the last, may be truncated.
    D=lo*B[-1]+delta*sum(B[1:])+delta*w
    # The two endpoint scores lie in [lo,hi], and the highest bin
    # includes all larger scores clipped to hi.
    D=min(D,hi*B[-1]+delta*w)
    kc=edge(beta,g,hi)
    kg=edge(beta,g,g)
    load=L*kc+Lh*(kg-kc)
    s0=(h+B[-1])/2
    s1=(D+h*hi)/2+max(Lh,wn)*(g-hi)
    return dict(B=B,L=L,Lh=Lh,h=h,D=ceil(D),load=ceil(load),
                s0=ceil(s0),s1=ceil(s1))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    k=int(argv[1]) if len(argv)>1 else 4
    for i,raw in enumerate(cases):
        p={name:F(v) for name,v in raw.items()}
        for j in (1,2,3):
            out=ordered(**p,k=k,j=j)
            print("case",i+1,"grid",k,"widths",j,"cumulative",out['B'],
                  "active",out['L'],out['Lh'],"h",out['h'],"per million",
                  {key:unit(out[key]) for key in ('load','D','s0','s1')},flush=True)
