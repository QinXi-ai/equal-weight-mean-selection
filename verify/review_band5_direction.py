"""Keep separate upper and lower regression bounds under a one-sided cap."""
from sys import argv
from collections import Counter
from anchor_rational import F,hi
import review_band6_joint as joint
import review_band5_signed2 as pipeline
import review_band5_cap as cap
import review_axis_latent as latent

g=cap.g
counts=Counter()


def linear(low,high,h,D,upmass,lomass):
    assert 0<h<=1 and min(upmass,lomass)>=0
    cap.stats['law']+=1
    def bound(r,s):
        return cap.upper(r+s*low,r+s*high,h,upmass,lomass)
    return bound


def directional(den,ranges,bound):
    assert den>0 and len(ranges)==4
    def extrema(row,sign=1):
        return hi(max(bound(sign*r,sign*s) for r,s in row)/den)
    top=tuple(extrema(row) for row in ranges)
    bot=tuple(extrema(row,-1) for row in ranges[:3])
    Q=max(top[0],bot[0])
    Wp,Wn=top[1],bot[1]
    return Q,max(Wp,Wn),top[2],top[3],bot[2],max(Wp,Wn-2),Wn


def regression(m,c,e,G,GL,lower):
    data=joint.rectangles(m,c,e,G,GL,lower)
    if data is None:return None
    return lambda bound:directional(*data,bound)


def evaluate(Q,W,E,EA,Ep,Wcore,Wn,v,G,f):
    assert 0<=Wcore<=W and min(E,EA,Ep)>=0
    counts['choices']+=1
    counts['strict W']+=int(Wcore<W)
    counts['asymmetric']+=int(E<Ep)
    if E>=1-G:score=F(10**6)+E
    else:
        item=f*(1+Wcore)/(1-E/(1-G))
        score=max(item,EA*3)+E+Ep/3
    return F(0),Q,W,v,E,EA,Ep,Wcore,Wn,score


def run(*args,**kwargs):
    assert args[-1]=='mean'
    old=joint.regression,cap.linear,latent.evaluate
    try:
        print('separate regression directions',flush=True)
        joint.regression,cap.linear,latent.evaluate=regression,linear,evaluate
        return pipeline.run(*args,**kwargs)
    finally:
        joint.regression,cap.linear,latent.evaluate=old
        print('direction checks',counts,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
