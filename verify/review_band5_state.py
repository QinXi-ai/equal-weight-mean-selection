"""Allow the amplitude scale to depend on the exceptional outcome."""
from sys import argv
from anchor_rational import F
import review_band5_grid as grid
import review_band5_signed as signed

g=grid.g


def amplitude(l,cap,d,p,q,height,core,Lam):
    # When delta<0 the exact ratio A/a_X is l/(p0+delta). Otherwise a_X>=1.
    assert l>0 and cap>0 and 0<p and 0<q<=1 and height<=q*Lam and core<=Lam
    return max(max(core,height)*cap,height*l/max(p*q,l-d))/Lam


def run(*args,n=12,r6=False,diagnostic=False,split=None):
    assert not hasattr(g,'state_amplitude')
    try:
        g.state_amplitude=amplitude
        print('outcome dependent amplitude',flush=True)
        if diagnostic or split is not None:
            return signed.run(*args,n=n,r6=r6,diagnostic=diagnostic,maxsplit=split or 4)
        return grid.run(*args,n=n,r6=r6)
    finally:del g.state_amplitude


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
