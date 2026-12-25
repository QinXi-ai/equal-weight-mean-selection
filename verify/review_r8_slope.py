"""Use the R6 unit-slope and centered edge estimates with the R8 water profile."""
import ast
import os
from fractions import Fraction as F
from json import dump
from pathlib import Path
from sys import argv
from types import FunctionType
from review_r8_edges import plan


REPAIRS=tuple(f'lo{k}{j}' for k,n in [('a',6),('b',5),('c',3)] for j in range(n))


def imports(*initial):
    files={'review_signs_128_v1.jsonl'}
    todo=list(initial)
    while todo:
        path=todo.pop()
        if path in files:continue
        files.add(path)
        for node in ast.walk(ast.parse(Path(path).read_text(encoding='utf-8-sig'))):
            names=[]
            if isinstance(node,ast.ImportFrom) and node.module:names.append(node.module)
            if isinstance(node,ast.Import):names.extend(m.name for m in node.names)
            todo.extend(n+'.py' for n in names if Path(n+'.py').is_file())
    return sorted(files)


def recipe(path,engine):
    assert engine in ('default','fraction')
    files=imports(Path(__file__).name)
    jobs=[[f'shm_r8_slope_{engine}_{key}.log',['review_r8_slope.py',engine,key]]
          for key in REPAIRS]
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':len(jobs)},dst,indent=1)
        dst.write('\n')


def run(engine,names):
    assert engine in ('default','fraction')
    if engine=='fraction':os.environ['COLT_FRACTION']='1'
    import review_r8_wide as wide
    import review_r8_zero as zero
    import review_band6_slope as slope
    import review_band6_edge as edge
    g=wide.g
    assert g is slope.g is edge.g
    if engine=='fraction':assert g.F is F
    rows=plan()
    names=names or list(REPAIRS)
    assert len(names)==len(set(names)) and all(k in REPAIRS for k in names)
    print('R8 slope',g.F.__name__,'jobs',names,flush=True)
    g.table()
    area=F(0)
    old=wide.no_pruning,g.box
    assert not hasattr(g,'slope_moments') and not hasattr(g,'edge_ratio')
    try:
        wide.no_pruning=zero.geometry_slices
        g.slope_moments=slope.moments
        g.box=FunctionType(slope.box.__code__,vars(g),slope.box.__name__,slope.box.__defaults__)
        g.edge_ratio=edge.ratio
        for key in names:
            r,s,l,h,*_=map(F,rows[key])
            wide.sector(*rows[key],limit=15000)
            area+=(1/r-1/s)*(h-l)
    finally:
        wide.no_pruning,g.box=old
        del g.slope_moments,g.edge_ratio
    print('PASS R8 slope',names,'area',area,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(*argv[2:])
    else:run(argv[1],argv[2:])
