"""R8 t-profile by breadth-first Fraction replay of the same adaptive tree.

The pool is created only after the profile and signed bounds are installed.
No worker files are used. Each child inherits a private copy of the bounds.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from json import dump
from contextlib import nullcontext
import os
from sys import argv
from review_r8_focus import HARD
from review_r8_slope import imports


def evaluate(b):
    import guard_axis_shift as g
    assert g.F is F
    old=g.box.counters.copy()
    res=g.box(*b)
    return res,g.box.counters-old


def breadth(g,workers,maxdepth=54,limit=45000):
    from multiprocessing import get_context
    assert g.F is F and 1<=workers<=8 and limit==45000
    Bmax=g.Vmax-g.quarter+g.defect
    todo=[(F(0),Bmax,F(0),g.e,F(0),F(1))]
    volume=F(0)
    count=skip=depth=0
    maxima={}
    stats=Counter()
    pool=nullcontext(None) if workers==1 else get_context('fork').Pool(workers)
    with pool as proc:
        for n in range(maxdepth+1):
            if not todo:break
            child=[]
            pending=map(evaluate,todo) if proc is None else proc.imap(evaluate,todo,chunksize=1)
            for b,(row,delta) in zip(todo,pending,strict=True):
                l,h,a,c,x,y=b
                stats.update(delta)
                if isinstance(row,dict):
                    volume+=(h-l)*(c-a)*(y-x)
                    count+=1
                    depth=max(depth,n)
                    if not row:skip+=1
                    for k,v in row.items():maxima[k]=max(maxima.get(k,F(0)),g.up(v))
                    if count%10000==0:print('progress',count,skip,depth,flush=True)
                    continue
                assert n<maxdepth and count<=limit,(b,row,n,count)
                scores=((h-l)/(h+F('.1')),3*(c-a),y-x)
                idx=2*max(range(3),key=scores.__getitem__)
                m=(b[idx]+b[idx+1])/2
                for edge in ((b[idx],m),(m,b[idx+1])):
                    child.append(b[:idx]+edge+b[idx+2:])
            todo=child
    assert not todo and volume==Bmax*g.e and type(volume) is F
    assert all(type(v) is F for v in maxima.values())
    assert list(maxima)=='M act eps anchor small W Lam R X energy kdy dz ratio ik iS'.split()
    assert 0<=skip<count<=limit and 0<maxima['ratio']<=1
    if workers==1:assert g.box.counters==stats
    else:
        assert not g.box.counters
        g.box.counters.update(stats)
    print('PASS',g.case,g.cut,g.fall,'boxes',count,'excluded',skip,'depth',depth,'volume',volume,flush=True)
    for k,v in maxima.items():print(k,'<=',-((-v*10**6)//1),'/ 1000000')
    return count,skip,maxima


def run(workers,key):
    os.environ['COLT_FRACTION']='1'
    import review_r8_tprofile as profile
    import review_r8_wide as wide
    assert key in HARD and wide.g.F is F
    old=wide.sector
    def sector(*args,**kwargs):
        g=wide.g
        prior=g.verify
        try:
            g.verify=lambda **kw:breadth(g,int(workers),**kw)
            return old(*args,**kwargs)
        finally:g.verify=prior
    try:
        wide.sector=sector
        profile.run('fraction',[key])
    finally:wide.sector=old


def recipe(path):
    jobs=[[f'shm_r8_tprofile_fraction_{k}.log',['review_r8_parallel.py','4',k]] for k in HARD]
    jobs.extend([f'shm_r8_tprofile_default_{k}.log',['review_r8_tprofile.py','default',k]] for k in HARD)
    files=imports(Path(__file__).name)
    assert len(jobs)==14 and not any(f.endswith('.csv') for f in files)
    assert not any(Path(f).exists() for f,cmd in jobs)
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':14},dst,indent=1)
        dst.write('\n')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(argv[2])
    else:run(*argv[1:])
