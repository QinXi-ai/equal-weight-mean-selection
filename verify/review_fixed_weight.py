"""Support of fixed-count, uniform-first-and-second-moment samples.

All supports here are normalized by the range of the original scores.
The marker 'bias' is an *absolute* pre-existing error, also normalized.
"""
from fractions import Fraction as F
from functools import lru_cache

from review_local_mass import up, ceil


def scalar(mu):
    return max(2+min(F(1),mu),F(5,4)+up(mu))


def enough(B,A=F(0),lo=F(0)):
    """Uniform lower bound for allowable mean if signed bias is in [lo,A].

    Target is |bias + Z - E Z| <= B. Costs have range <=1 and minimum
    zero.  The two possible orientations use opposite signed biases.
    """
    assert lo<=A
    if B-A<2 or B+lo<0:
        return F(0)
    cap=B+lo  # The lower tail is then automatic, use one-sided upper.
    for delta in (F(2),F(1)):
        d=B-delta
        L,U=d+lo,d-A
        LU=d*d-max(A*A,lo*lo)
        if min(L,U)<3-delta:
            continue
        if delta==2:
            cap=max(cap,LU)
        else:
            # (L*U-mu)(L-1) >= U/(L+U)*(mu-L).
            g=(d-lo)/(2*d)
            cap=max(cap,((L-1)*LU+g*L)/(L-1+g))
    return cap


@lru_cache(None)
def shifted(k,bias):
    """k finite outputs with total range <= k and each range <= 1."""
    assert k>=0 and bias>=0
    if not k:
        return bias
    if not bias:
        return min(F(k),scalar(F(k,2)))
    # Both orientations with the separate-group lemma, or the unshifted
    # two-sided result.  Optionally improve by combining the orientations.
    hi=ceil(min(bias+min(k,scalar(F(k,2))),max(up(bias*bias+F(k,2))+2,bias+3)))
    lo=bias
    for _ in range(14):
        mid=ceil((lo+hi)/2)
        if enough(mid,bias,F(0))+enough(mid,F(0),-bias)>=k:
            hi=mid
        else:
            lo=mid
    return hi


@lru_cache(None)
def single(n,k,depth=4):
    assert 0<=k<=n
    k=min(k,n-k)
    if k==0:
        return F(0)
    ans=F(k*(n-k),n)
    if depth and k>=4:
        d,r=divmod(n,k)
        residual=single(n,r*(d+1),depth-1)/(d*(d+1))
        ans=min(ans,scalar(F(k,2))+residual)
    return ceil(ans)


def combined(groups,bias=F(0),depth=4):
    """Use one single weighted draw over all representatives.

    Up to 'depth' levels of secondary long-group assignment.  A class
    may instead be sampled directly and charged by its trivial range.
    """
    assert depth>=0 and bias>=0
    states={0:F(bias)}
    for n,k in groups:
        assert 0<=k<=n
        k=min(k,n-k)
        if not k:
            continue
        d,r=divmod(n,k)
        assert d>=2
        cost=single(n,r*(d+1),depth)/(d*(d+1))
        new={}
        for t,a in states.items():
            for count,eps in ((t,a+single(n,k,depth)),(t+k,a+cost)):
                new[count]=min(new.get(count,eps),eps)
        states=new
    return min(shifted(t,ceil(a)) for t,a in states.items())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    for groups in (((180,30),),((100,16),(80,14)),((90,15),(90,15)),
                   ((105,19),(87,13)),((60,10),(60,10),(60,10))):
        print('PASS',groups,'per million upper by prior',
              {i:-int((-combined(groups,F(i))*10**6)//1)
               for i in (0,1,2,3,4,5,6,8)},flush=True)
