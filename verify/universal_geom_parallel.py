"""Parallel traversal of exactly the single-process rational cell tree.

Usage: python -B -u universal_geom_parallel.py INDEX METHOD DEPTH LIMIT JOBS D,N ...
Check each emitted CSV independently with universal_geom_rotate.py check CSV.
"""
from collections import Counter,deque
from concurrent.futures import FIRST_COMPLETED,ProcessPoolExecutor,wait
from multiprocessing import get_context,get_all_start_methods
from pathlib import Path
from time import monotonic
from universal_geom_batch import publish
from universal_geom_frontier import choose
from universal_geom_rotate import METHODS


LEAVES=('capacity','water','direct','layers','condition','split-condition',
        'rotate','skew','pivot','corner','marked','maximum','dual','refine')


def initialise(method,d,n,h,top):
    global cell
    cell=METHODS[method](d,n,h)
    cell.top=top


def balance(count,remaining):
    assert count['nodes']==2*sum(count[k] for k in LEAVES)+remaining-1
    assert sum(count['y-'+k] for k in LEAVES)>=count['refine']


def visit(seed,depth,quantum):
    cell.stats=Counter()
    cell.fail=None
    stack=[seed]
    ok=cell.visit(stack,depth,1500000,quantum=quantum)
    if ok:
        balance(cell.stats,len(stack))
    return ok,cell.stats,stack,cell.fail


def traverse(parent,roots,depth,limit,method,h,jobs):
    assert len(roots)==1
    d,n=parent.d,parent.n
    waiting=deque(roots)
    active=set()
    start=monotonic()
    last=0
    context=get_context('fork' if 'fork' in get_all_start_methods() else 'spawn')
    with ProcessPoolExecutor(max_workers=jobs,mp_context=context,
                             initializer=initialise,initargs=(method,d,n,h,parent.top)) as pool:
        while waiting or active:
            while waiting and len(active)<jobs:
                seed=waiting.popleft()
                # Small work packets keep long edge branches balanced.
                quantum=1 if len(active)+len(waiting)<2*jobs else 6
                active.add(pool.submit(visit,seed,depth,quantum))
            done,active=wait(active,return_when=FIRST_COMPLETED)
            for item in done:
                ok,s,children,fail=item.result()
                if not ok:
                    parent.fail=fail
                    return False
                parent.stats['depth']=max(parent.stats['depth'],s.pop('depth',0))
                parent.stats.update(s)
                waiting.extend(children)
            balance(parent.stats,len(active)+len(waiting))
            if parent.stats['nodes']>limit:
                print('node limit',d,n,limit,flush=True)
                return False
            if parent.stats['nodes']>=last+1000:
                last=parent.stats['nodes']
                print('progress',d,n,last,'pending',len(active)+len(waiting),
                      'seconds',round(monotonic()-start,2),dict(parent.stats),flush=True)
    balance(parent.stats,0)
    return True


def run(index,method,depth,limit,jobs,candidates):
    assert 1<=jobs<=256 and method in METHODS and 1<=depth<=40
    assert 1<=limit<=1500000 and index>=10 and candidates
    assert len(set(candidates))==len(candidates)
    stem=f'universal_geom_rotate{index}'
    assert not any(Path(stem+suffix).exists() for suffix in ('.log','.csv'))
    passed={}
    for d,n in candidates:
        assert d>n>=12
        choice=choose(d,n)
        h=0 if choice==n else choice
        z=METHODS[method](d,n,h)
        def dispatch(parent,roots,depth,limit):
            return traverse(parent,roots,depth,limit,method,h,jobs)
        print('start',d,n,h,method,depth,jobs,flush=True)
        start=monotonic()
        ok=z.certify(depth,limit,dispatch=dispatch)
        print('cell',d,n,h,ok,dict(z.stats),'seconds',round(monotonic()-start,2),
              '' if ok else tuple(map(float,z.fail or ())),flush=True)
        if not ok:continue
        balance(z.stats,0)
        passed[d,n,h,method,depth]=z.stats
        publish(stem,passed)
    print('verified',len(passed),'of',len(candidates),flush=True)


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Run without -O')
    _,idx,method,depth,limit,jobs,*entries=sys.argv
    run(int(idx),method,int(depth),int(limit),int(jobs),
        [tuple(map(int,entry.split(','))) for entry in entries])
