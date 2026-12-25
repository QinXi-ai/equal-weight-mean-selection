"""A one-sided conditional cap, used on the same law for every regression row."""
from collections import Counter
from sys import argv
from anchor_rational import F
import review_axis_latent as latent
import review_band5_weight as weight

g=weight.g
stats=Counter()


def upper(x,y,h,upmass,lomass):
    # Under Delta_U+h Delta_L <= 2 and Delta_U >= -U, Delta_L >= -L.
    q=max(F(0),x/h,y)
    return 2*q+(h*q-x)*lomass+(q-y)*upmass


def linear(low,high,h,D,upmass,lomass):
    assert 0<h<=1 and min(upmass,lomass)>=0
    stats['law']+=1
    def bound(r,s):
        x=r+s*low
        y=r+s*high
        return max(upper(x,y,h,upmass,lomass),upper(-x,-y,h,upmass,lomass))
    return bound


def run(*args,**kwargs):
    old=latent.linear
    try:
        print('one-sided weighted cap',flush=True)
        latent.linear=linear
        return weight.run(*args,**kwargs)
    finally:
        latent.linear=old
        print('one-sided cap checks',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
