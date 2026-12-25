"""Use more tilt choices when proving the fixed-size residual guard."""
from sys import argv
from anchor_rational import F
import review_band7_axis as axis
import review_band7_filter as filt
from review_axis_latent import direct,shapes


TILTS=tuple(map(F,('1','.8','.7','.65','.6','.575','.55','.525','.5',
                   '.475','.45','.425','.4','.35','.3','.25')))


def select(*args):
    row=direct(*args,tilts=TILTS)
    return row or axis.g.latentscore(*args)


def run(R,end,x,z,width,c='.185',drop='.29',depth=54,limit=8000,mode='many'):
    assert mode in ('many','full','quick')
    old=axis.scores
    try:
        print('tilt method',mode,'parameters',R,end,x,z,width,c,drop,depth,limit,flush=True)
        if mode=='many':axis.scores=select
        how='polydirect' if mode=='full' else 'polyfast'
        return filt.run(R,end,x,z,width,c,drop,how,depth,limit)
    finally:
        axis.scores=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
