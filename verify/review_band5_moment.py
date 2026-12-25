"""Use the exact mean-zero residual reciprocal bound with a finite upper endpoint."""
from collections import Counter
from sys import argv
from anchor_rational import F,hi
import review_band5_signed as signed
import review_band5_sign as pipeline

g=pipeline.g
stats=Counter()


def residual_cost(available,T0,D,C,U,K,B):
    """Here T0 >= T-U mu, D >= A-s/U, C >= max_J Z, U <= real U."""
    assert available>=0 and min(T0,D,C,U,K,B)>0
    u=min(K,D+C/U)
    v=T0*D*C
    stats['considered']+=1
    return hi(available*u*v/((v+available*u)*B))


def run(*args,**kwargs):
    assert not hasattr(signed,'residual_cost')
    try:
        print('mean-zero residual reciprocal bound',flush=True)
        signed.residual_cost=residual_cost
        return pipeline.run(*args,**kwargs)
    finally:
        del signed.residual_cost
        print('residual moment checks',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
