"""Replay all registered universal geometry cell certificates in one command.

Run from the full_table_20261223 directory. All files are read-only.
  python -B -u universal_geom_replay.py --jobs 32
  python -B universal_geom_replay.py --files
--only is a diagnostic subset and never prints a full-ledger completion.
"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor,as_completed
from contextlib import redirect_stdout
from csv import reader
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from multiprocessing import get_all_start_methods,get_context
from pathlib import Path
from time import monotonic

from universal_geom_cells import HEADER,base,allowed,candidates,cell,Guard
from universal_geom_center_cells import previous,Guard as CenterGuard
from universal_geom_frontier import old_cells,covered_onset,whole,Guard as MinGuard
from universal_geom_minimum import guard,certify
from universal_geom_four import Four
from universal_geom_rotate import METHODS,report
from universal_geom_parallel import traverse,balance


TABLES={'cells1':258,'cells2':145,'center_cells1':91,'frontier1':555,
        'minimum1':1115,'four1':34,'four2':14,'four3':15}
TABLES.update({'rotate'+str(index):count for index,count in (
    (1,1),(2,4),(3,2),(4,3),(5,2),(6,5),(7,1),(8,1),(9,1),
    (10,1),(11,2),(12,1),(15,3),(17,1),(18,1),(19,1),(22,1),(23,1),(24,1))})
SOURCES=('anchor_rational finite_bridge_geometry finite_bridge_rows '
         'finite_bridge_switch guard_contrast outward review_local_mass').split()
SOURCES+=['universal_geom_'+s for s in (
    'adaptive adaptive_guard batch cells center_cells center_guard centered dual '
    'four frontier guard min_guard minimum parallel replay rotate spread '
    'pair pair_audit adaptive_audit audit mixed_audit mixed_guard positive_audit').split()]
READONLY=('finite_bridge_anchor.csv','finite_bridge_switch_cores.csv',
          'finite_bridge_extension_cores.csv')
LIMIT=1500000


def path_for(name):
    return Path('universal_geom_'+name+'.csv')


def inputs():
    return ([Path(s+'.py') for s in SOURCES]+[Path(s) for s in READONLY]+
            [path_for(s) for s in TABLES]+[Path('universal_geom_hint.cpp')])


def prove_parameter(name):
    # The two additional rows are used only by the extended layer test.
    # Run the exact interval certificate and independently differentiate
    # the covariance formula on the same rational examples as pair_audit.
    from universal_geom_pair import CASES,certify as certify_pair
    from universal_geom_pair_audit import audit
    from universal_geom_rotate import ExtendedShape
    a,b,c,p,cap,k,t=CASES[name]
    assert c==5 and t==4
    fraction=lambda x:Fraction(int(x.numerator),int(x.denominator))
    assert (a,b,p,cap,k)==tuple(map(fraction,ExtendedShape.rows['ABCDE'.index(name)]))
    out=StringIO()
    with redirect_stdout(out):
        certify_pair(name)
    text=out.getvalue().strip().splitlines()
    assert len(text)==2 and text[1].startswith('PASS leaves ')
    rows=[audit(CASES[name],root,n,seed) for seed in range(3)
          for root,n in [(Fraction(2,3),14),(Fraction(5,8),17),(Fraction(3,5),20)]]
    assert len(rows)==9 and sum(s[0] for s in rows)==27
    return ' '.join(text)+' matrices 9 directions 27'


def load(name):
    path=path_for(name)
    if name.startswith('rotate'):header=(*HEADER[:3],'method','depth')
    elif name.startswith(('four','minimum')):header=HEADER[:3]
    else:header=HEADER
    with path.open(encoding='ascii') as stream:
        rows=reader(stream)
        assert tuple(next(rows))==header,path
        data=[]
        for row in rows:
            assert len(row)==len(header),(path,row)
            d,n,h=map(int,row[:3])
            if name.startswith('rotate'):
                method,depth=row[3],int(row[4])
                assert method in METHODS and d>n>=12 and 1<=depth<=40,row
                data.append((d,n,h,method,depth))
            elif name.startswith('four'):
                assert d>n>=12,row
                data.append((d,n,h,'four',22))
            else:
                data.append((d,n,h,*row[3:]))
    assert len(data)==TABLES[name],(path,len(data),TABLES[name])
    keys=[r[:2] for r in data]
    assert sorted(set(keys))==keys,(path,'unsorted or duplicate rows')
    return data


@lru_cache(None)
def prior(name):
    if name.startswith('cells'):return base(),Guard
    if name=='center_cells1':return previous(),CenterGuard
    assert name=='frontier1'
    return old_cells(),MinGuard


index=lru_cache(None)(candidates)


def tree(row,jobs):
    d,n,h,method,depth=row
    z=(Four if method=='four' else METHODS[method])(d,n,h)
    def dispatch(parent,roots,depth,limit):
        return traverse(parent,roots,depth,limit,method,h,jobs)
    ok=z.certify(depth=depth,limit=LIMIT,dispatch=dispatch if jobs>1 else None)
    assert ok,(row,z.fail,z.stats)
    balance(z.stats,0)
    if method=='four':
        assert sum(z.stats[k] for k in ('direct','layers','y-direct','y-layers'))>0
        assert z.stats['nodes']==2*sum(z.stats[k] for k in
            ('water','capacity','direct','layers','refine'))-1
    else:
        report({row:z.stats},StringIO())
    return z.stats


def single(name,row):
    d,n,h,*details=row
    stats=Counter()
    if name.startswith(('rotate','four')):
        stats=tree(row,1)
    elif name=='minimum1':
        g=guard(d,n,h)
        assert g is not None and certify(g,stats),(name,row,stats)
    else:
        old,check=prior(name)
        assert allowed(d,n,old),(name,row)
        tag,m,l,r=details
        if name=='frontier1':
            assert not covered_onset(d,n),(name,row)
        if tag=='whole':
            assert name=='frontier1' and m==l==r==''
            assert whole(d,n,h,stats),(name,row,stats)
        else:
            assert tag in ('base','switch'),(name,row)
            got=cell(d,n,h,index(),stats,guard=check)
            assert got==(d,n,h,tag,int(m),Fraction(l),Fraction(r)),(name,row,got)
    return stats


def replay(names,jobs,full):
    started=monotonic()
    seen=set()
    regular=0
    by_file={}
    short=[]
    long=[]
    for name in names:
        path=path_for(name)
        rows=load(name)
        by_file[name]=set(rows)
        for row in rows:
            assert row[:2] not in seen,(name,row,'repeated cell')
            seen.add(row[:2])
            regular+=int(row[2]==0)
            # A work item is one full cell. Split the expensive rotation
            # trees internally as in the original parallel certificate.
            target=long if (name.startswith('rotate') and jobs>1) else short
            target.append((name,row))
        print('manifest',path.name,len(rows),sha256(path.read_bytes()).hexdigest(),
              flush=True)
    total=Counter()
    completed=0
    parameters=('D','E') if any(row[3]=='extended' for name,row in short+long
                                 if name.startswith('rotate')) else ()
    def add(name,row,stats):
        nonlocal completed
        by_file[name].remove(row)
        completed+=1
        if 'nodes' in stats:
            print('tree',name,*row,dict(stats),flush=True)
            total['nodes']+=stats['nodes']
            total['maxdepth']=max(total['maxdepth'],stats['depth'])
            total['refine']+=stats['refine']
        if not by_file[name]:
            print('verified',name,TABLES[name],flush=True)
        if completed%100==0:
            print('progress',completed,'of',len(seen),
                  'seconds',round(monotonic()-started,2),flush=True)
    if jobs==1:
        for tag in parameters:print(prove_parameter(tag),flush=True)
        for name,row in short:add(name,row,single(name,row))
    elif short or parameters:
        context=get_context('fork' if 'fork' in get_all_start_methods() else 'spawn')
        with ProcessPoolExecutor(max_workers=min(jobs,len(short)+len(parameters)),
                                 mp_context=context) as pool:
            checks=[pool.submit(prove_parameter,tag) for tag in parameters]
            tasks={pool.submit(single,name,row):(name,row) for name,row in short}
            for task in as_completed(tasks):
                name,row=tasks[task]
                add(name,row,task.result())
            for check in checks:print(check.result(),flush=True)
    for name,row in long:
        print('start tree',name,*row,'jobs',jobs,flush=True)
        add(name,row,tree(row,jobs))
    assert completed==len(seen)==sum(TABLES[name] for name in names)
    assert not any(by_file.values())
    if full:assert len(names)==len(TABLES)
    print('PASS','all registered tables' if full else 'subset',
          'files',len(names),'distinct cells',completed,'regular',regular,
          'adjacent',completed-regular,'dimensions',len({d for d,n in seen}),
          'four and rotate',dict(total),'seconds',round(monotonic()-started,2),
          flush=True)


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('--jobs',type=int,default=1)
    cli.add_argument('--only',nargs='+',choices=tuple(TABLES))
    cli.add_argument('--files',action='store_true')
    args=cli.parse_args()
    assert 1<=args.jobs<=256
    if args.files:
        paths=inputs()
        assert all(p.is_file() for p in paths),[str(p) for p in paths if not p.is_file()]
        for path in paths:print(path)
        return
    names=args.only or list(TABLES)
    assert len(set(names))==len(names)
    replay(names,args.jobs,args.only is None)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main()
