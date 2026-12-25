"""Full rational cell checks with an incremental, sorted list of successes.

The manifest and its summary are reproducible by running
universal_geom_rotate.py check <manifest>. All other trials remain in
the separate progress log and are never claimed as negative results.
"""
from csv import writer
from pathlib import Path
from time import monotonic
from universal_geom_frontier import choose
from universal_geom_rotate import METHODS, report


def publish(stem,passed):
    log=Path(stem+'.log')
    csv=Path(stem+'.csv')
    draft_log=log.with_suffix('.log.new')
    draft_csv=csv.with_suffix('.csv.new')
    with draft_log.open('w',encoding='ascii') as file:
        report(passed,file)
    with draft_csv.open('w',encoding='ascii',newline='') as file:
        out=writer(file,lineterminator='\n')
        out.writerow(['d','n','h','method','depth'])
        out.writerows(sorted(passed))
    draft_log.replace(log)
    draft_csv.replace(csv)


def run(index,method,depth,limit,candidates):
    assert method in METHODS and 0<depth<=40 and 0<limit<=1500000
    assert index>=10 and candidates and len(set(candidates))==len(candidates)
    stem=f'universal_geom_rotate{index}'
    assert not any(Path(stem+ext).exists() for ext in ('.csv','.log'))
    passed={}
    for d,n in candidates:
        assert d>n>=12
        branch=choose(d,n)
        h=0 if branch==n else branch
        now=monotonic()
        print('start',d,n,h,method,depth,flush=True)
        z=METHODS[method](d,n,h)
        ev=z.evaluate
        def watch(*args,**kwargs):
            if not kwargs.get('ybox') and z.stats['nodes']%1000==0:
                print('progress',d,n,z.stats['nodes'],
                      round(monotonic()-now,1),dict(z.stats),flush=True)
            return ev(*args,**kwargs)
        z.evaluate=watch
        ok=z.certify(depth=depth,limit=limit)
        print('cell',d,n,h,ok,dict(z.stats),'seconds',round(monotonic()-now,2),
              '' if ok else tuple(map(float,z.fail or ())),flush=True)
        if ok:
            passed[d,n,h,method,depth]=z.stats
            publish(stem,passed)
        del z,ev
    print('verified',len(passed),'of',len(candidates),flush=True)


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Run without -O')
    _,idx,method,depth,limit,*entries=sys.argv
    run(int(idx),method,int(depth),int(limit),
        [tuple(map(int,s.split(','))) for s in entries])
