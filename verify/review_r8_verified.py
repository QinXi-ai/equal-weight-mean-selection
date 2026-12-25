"""Independent standard-library replay of the R8 middle and exterior rectangles."""
import os
import sys
from pathlib import Path
from fractions import Fraction as F
from json import dump
from review_r8_edges import plan as outer
from review_r8_mid import plan as middle
from review_r8_slope import imports,REPAIRS


def plan():
    rows=middle()
    rows.update({k:v for k,v in outer().items() if k not in REPAIRS})
    assert len(rows)==47
    return rows


def recipe(path):
    files=imports(Path(__file__).name)
    jobs=[[f'shm_r8_verified_fraction_{key}.log',['review_r8_verified.py','fraction',key]]
          for key in plan()]
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':20},dst,indent=1)
        dst.write('\n')


def run(engine,names):
    assert engine in ('default','fraction')
    if engine=='fraction':os.environ['COLT_FRACTION']='1'
    import review_r8_wide as wide
    import review_r8_zero as zero
    g=wide.g
    if engine=='fraction':assert g.F is F
    rows=plan()
    names=names or list(rows)
    assert len(names)==len(set(names)) and all(k in rows for k in names)
    print('R8 verified',g.F.__name__,'jobs',names,flush=True)
    g.table()
    area=F(0)
    old=wide.no_pruning
    try:
        wide.no_pruning=zero.geometry_slices
        for key in names:
            r,s,l,h,*_=map(F,rows[key])
            rule=wide.sector if key.startswith('lo') else g.sector
            rule(*rows[key],limit=15000)
            area+=(1/r-1/s)*(h-l)
    finally:wide.no_pruning=old
    print('PASS R8 verified',names,'area',area,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if sys.argv[1:2]==['recipe']:recipe(sys.argv[2])
    else:run(sys.argv[1],sys.argv[2:])
