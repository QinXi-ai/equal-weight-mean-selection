"""Use a smaller admissible center threshold in seven low-z rectangles."""
import os
from fractions import Fraction as F
from json import dump
from pathlib import Path
from sys import argv
from review_r8_slope import imports,REPAIRS
from review_r8_edges import plan as edges


HARD=tuple(k for k in REPAIRS if k in ('loa0','loa1','loa2','loa3','lob0','lob1','lob2'))


def plan():
    assert len(HARD)==7
    rows={k:[*v[:5],'.175','.10'] for k,v in edges().items() if k in HARD}
    for row in rows.values():
        c,f=map(F,row[-2:])
        assert c>=F('.15') and 0<=f<1
        for y in (F(0),F('.91')):
            assert c*c*(1-f*y)>=F('.15')**2*(1-y/4)
    return rows


def recipe(path,engine,*keys):
    assert engine in ('default','fraction')
    names=keys or HARD
    assert len(names)==len(set(names)) and all(k in HARD for k in names)
    jobs=[[f'shm_r8_focus_{engine}_{key}.log',['review_r8_focus.py',engine,key]]
          for key in names]
    files=imports(Path(__file__).name)
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':len(jobs)},dst,indent=1)
        dst.write('\n')


def run(engine,names):
    assert engine in ('default','fraction')
    if engine=='fraction':os.environ['COLT_FRACTION']='1'
    import review_r8_slope as slope
    import review_r8_exact as exact
    names=names or list(HARD)
    assert len(names)==len(set(names)) and all(k in HARD for k in names)
    old=slope.plan
    try:
        slope.plan=plan
        exact.run(engine,names)
    finally:slope.plan=old
    print('PASS R8 focus',names,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(*argv[2:])
    else:run(argv[1],argv[2:])
