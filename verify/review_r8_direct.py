"""R8 small z. Choose one complete exception law before the count bounds."""
from review_r8_slope import REPAIRS,imports
import os
from fractions import Fraction as F
from json import dump
from pathlib import Path
from sys import argv


def recipe(path,engine,*keys):
    assert engine in ('default','fraction')
    files=imports(Path(__file__).name)
    names=keys or REPAIRS
    assert len(names)==len(set(names)) and all(k in REPAIRS for k in names)
    jobs=[[f'shm_r8_direct_{engine}_{key}.log',['review_r8_direct.py',engine,key]]
          for key in names]
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':len(jobs)},dst,indent=1)
        dst.write('\n')


def run(engine,names):
    assert engine in ('default','fraction')
    if engine=='fraction':os.environ['COLT_FRACTION']='1'
    import review_axis_latent as law
    import review_r8_slope as slope
    g=law.g
    if engine=='fraction':assert g.F is F
    old=g.scores
    quick=tuple(map(g.F,('.3','.35','.4','.45','.5','.55','.6','.65','.75','1')))
    def scores(*args):
        fresh=law.direct(*args,tilts=quick)
        if fresh and fresh[4]<=g.F('.23'):return fresh
        fallback=old(*args)
        if not fallback or fallback[0]>1:return fresh or fallback
        if fresh and fresh[-1]<=fallback[-1]:return fresh
        return fallback
    try:
        g.scores=scores
        slope.run(engine,names)
        print('PASS R8 direct',g.F.__name__,names or list(REPAIRS),flush=True)
    finally:g.scores=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(*argv[2:])
    else:run(argv[1],argv[2:])
