"""Repeat every small-row, small-column and frontier certificate from scratch.

The public counter arithmetic lives in replay_table and verify_all.
This scheduler deduplicates the plans, records the complete successful
outputs one at a time and binds them to file digests and verifier code.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import argparse
import ast
import gc
import io
import json
import sys
import time

import replay_table as replay
import proof_catalog as cat
import sparse_replay
import fast_low


def digest(p):
    with p.open('rb') as f:
        h=sha256()
        for x in iter(lambda:f.read(2**20),b''):h.update(x)
    return h.hexdigest()


def code():
    todo=['replay_table','baseline_replay']
    files={}
    while todo:
        p=cat.HERE/(todo.pop()+'.py')
        if p.name in files or not p.is_file():continue
        files[p.name]=digest(p)
        for node in ast.walk(ast.parse(p.read_bytes())):
            if isinstance(node,ast.Import):
                todo.extend(s.name.split('.')[0] for s in node.names)
            if isinstance(node,ast.ImportFrom) and node.module:
                todo.append(node.module.split('.')[0])
    return dict(sorted(files.items()))


def plan():
    specs=[f'column-{n}' for n in range(4,12)]+[f'row-{d}' for d in range(8,32)]
    previous={}
    for p in sorted(cat.HERE.glob('verified_*.json')):
        data=json.loads(p.read_bytes())
        if p.name in ('verified_frontier1.json','verified_frontier2.json'):
            for s in data['groups']:
                assert s.startswith('cell-') and s not in specs
                specs.append(s)
        for k,r in data['files'].items():
            assert k not in previous or previous[k]['sha256']==r['sha256']
            previous[k]=r
    groups={s:list(replay.plan(s)) for s in specs}
    assert all(groups.values())
    keys=set().union(*(set(g) for g in groups.values()))
    assert not set(previous)-keys
    # Never infer proof membership from the mere presence of a file.
    actual={p.name:p.stat().st_size for p in (cat.HERE/'laws').iterdir()
            if p.name.endswith('.jsonl.gz')}
    size={}
    for k in sorted(keys):
        p=cat.file(k)
        if k in cat.SPECIAL:size[k]=p.stat().st_size
        else:
            assert p.parent==cat.HERE/'laws'
            size[k]=actual[p.name]
        assert size[k]>0
        if k in previous:
            assert previous[k]['bytes']==size[k]
            assert previous[k]['file']==p.relative_to(cat.HERE).as_posix()
    return groups,previous,size


def init():
    if not __debug__:raise RuntimeError('Run without -O')
    with redirect_stdout(io.StringIO()):
        sparse_replay.self_test()
        fast_low.self_test()


def work(key,verify_only=False):
    p=cat.file(key)
    before=p.stat()
    buf=io.StringIO()
    start=time.monotonic()
    if not verify_only:
        with redirect_stdout(buf):
            result=replay.run(key)
    h=digest(p)
    after=p.stat()
    assert (before.st_mtime_ns,before.st_size)==(after.st_mtime_ns,after.st_size)
    common=dict(file=p.relative_to(cat.HERE).as_posix(),bytes=after.st_size,sha256=h)
    if verify_only:return key,common
    cat.rows.matrix.cache_clear()
    replay.full.basic.cache_clear()
    replay.full.cleared.cache_clear()
    fast_low.entries.cache_clear()
    sparse_replay.clear()
    gc.collect()
    return key,dict(**common,seconds=round(time.monotonic()-start,3),
                    laws=result if type(result)==int else None,output=buf.getvalue().splitlines())


def lanes(count,previous,size):
    buckets=[[] for _ in range(count)]
    loads=[0]*count
    for k in sorted(size,key=lambda k:(-size[k],k)):
        j=loads.index(min(loads))
        loads[j]+=size[k]
        buckets[j].append(k)
    for k in range(count):
        buckets[k].sort(key=lambda key:(key in previous,-size[key],key))
    return buckets


def verify_entry(k,ret,previous,size):
    assert ret['bytes']==size[k]
    assert ret['file']==cat.file(k).relative_to(cat.HERE).as_posix()
    if k in previous:
        assert previous[k]['sha256']==ret['sha256'],k


def run(a):
    inputs=code()
    groups,previous,size=plan()
    assert a.count>=1 and 0<=a.lane<a.count and 1<=a.workers<=16
    chosen=lanes(a.count,previous,size)[a.lane]
    print('BEGIN',a.out,'plans',len(groups),'unique files',len(size),
          'total bytes',sum(size.values()),'lane',a.lane,'of',a.count,
          'chosen',len(chosen),'bytes',sum(size[k] for k in chosen),flush=True)
    checks={}
    for journal in a.resume:
        with Path(journal).open(encoding='utf-8') as f:
            head=json.loads(next(f))
            assert head['code']==inputs
            for line in f:
                if not line.endswith('\n'):break
                obj=json.loads(line)
                if 'key' not in obj:continue
                k=obj['key']
                if k not in chosen:continue
                assert k not in checks
                ret=obj['data']
                verify_entry(k,ret,previous,size)
                assert digest(cat.file(k))==ret['sha256']
                checks[k]=ret
    with Path(a.out).open('x',encoding='utf-8',newline='\n') as out:
        def record(obj):
            out.write(json.dumps(obj,ensure_ascii=True,separators=(',',':'))+'\n')
            out.flush()
        record(dict(code=inputs,groups=groups,chosen=chosen,python=sys.version,
                    lane=a.lane,count=a.count))
        for k,v in checks.items():record(dict(key=k,data=v))
        failures=[]
        with ProcessPoolExecutor(max_workers=a.workers,initializer=init) as pool:
            futures={pool.submit(work,k):k for k in chosen if k not in checks}
            start=time.monotonic()
            for f in as_completed(futures):
                k=futures[f]
                try:
                    name,r=f.result()
                    assert k==name and k not in checks
                    verify_entry(k,r,previous,size)
                except Exception as err:
                    import traceback
                    traceback.print_exc()
                    record(dict(failed=k,error=repr(err)))
                    failures.append(k)
                    continue
                checks[k]=r
                record(dict(key=k,data=r))
                print('PASS',len(checks),len(chosen),k,'bytes',r['bytes'],'s',r['seconds'],
                      'elapsed',round(time.monotonic()-start,2),flush=True)
        assert not failures and set(checks)==set(chosen),failures
        assert code()==inputs
        record(dict(complete=True,records=len(checks)))
    print('PASS fresh integer replay of all assigned certificates',len(checks),digest(Path(a.out)))


def check(a):
    inputs=code()
    groups,previous,size=plan()
    checked={}
    for name in a.files:
        with Path(name).open(encoding='utf-8') as f:
            head=json.loads(next(f))
            assert head['code']==inputs and head['groups']==groups
            chosen=set(head['chosen'])
            entries=[json.loads(s) for s in f]
        assert entries.pop()==dict(complete=True,records=len(chosen))
        assert {u['key']for u in entries}==chosen and len(entries)==len(chosen)
        for u in entries:
            k=u['key']
            assert k not in checked
            verify_entry(k,u['data'],previous,size)
            checked[k]=u['data']
    assert checked.keys()==size.keys()
    if a.hash:
        for k in checked:
            assert digest(cat.file(k))==checked[k]['sha256']
        print('PASS full reread and file hashes')
    assert all(set(names)<=set(checked) for names in groups.values())
    print('PASS fresh baseline',len(groups),'groups',len(checked),'distinct certificates',
          sum(size.values()),'bytes;',len(previous),'previous hashes agree')
    print('PASS plans for d=8..31, n=4..11 and',
          len([p for p in groups if p.startswith('cell-')]),'frontier cells')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    cli=argparse.ArgumentParser()
    commands=cli.add_subparsers(dest='action',required=True)
    build=commands.add_parser('run')
    build.add_argument('out')
    build.add_argument('--count',type=int,default=1)
    build.add_argument('--lane',type=int,default=0)
    build.add_argument('--workers',type=int,default=3)
    build.add_argument('--resume',nargs='*',default=[])
    verify=commands.add_parser('check')
    verify.add_argument('files',nargs='+')
    verify.add_argument('--hash',action='store_true')
    args=cli.parse_args()
    if args.action=='run':run(args)
    else:check(args)
