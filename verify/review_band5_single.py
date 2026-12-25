"""For one high label require only a nonnegative integer count."""
from sys import argv
from anchor_rational import F,hi
import review_band5_state as state

g=state.g


def anchor(eps,sd,H,A0,A1):
    assert min(H,A0,A1)>0
    short=sd-H-1
    return hi(max(F(0),eps+max(short/A0,short/A1)))


def run(*args,**kwargs):
    assert not hasattr(g,'singleton_anchor')
    try:
        print('one high label, integer lower limit',flush=True)
        g.singleton_anchor=anchor
        return state.run(*args,**kwargs)
    finally:del g.singleton_anchor


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
