"""Make a self-contained, read-only replay of every step used by a bridge table."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED
import ast
import csv
import hashlib
import json
import os
import subprocess
import sys
import time


PREFIX='finite_bridge_'
INITIAL="""
core
rows check cells.csv bands.csv
audit
switch check switch_cores.csv switch_cells.csv switch_bands.csv union.csv
switch_audit
extension check extension_cores.csv extension_cells.csv extension_bands.csv expanded.csv
switch_audit extension_cores.csv
geometry check anchor_cells.csv anchor.csv
geometry_audit
thin check thin_1.csv thinned_1.csv
twin check thinned_1.csv twin_1.csv twinned_1.csv
tight_rows check twinned_1.csv target_1.csv targeted_1.csv
tight_rows check targeted_1.csv front_1.csv fronted_1.csv
tight_rows check fronted_1.csv tail_1.csv tailed_1.csv --gradient
tight_rows check tailed_1.csv gap_1.csv gapped_1.csv --gradient
tight_rows check targeted_1.csv tight_1.csv tightened_1.csv --basic --blend
tight_rows check complete_1.csv min_1.csv complete_2.csv --minimum
tight_rows check fronted_1.csv center_1.csv centered_1.csv --center --basic
tight_rows check complete_3.csv short_1.csv complete_4.csv --minimum --gradient
tight_rows check complete_4.csv offset_1.csv complete_5.csv --minimum --offset
large check 513 999 large_1.csv large_bands_1.csv 1
lower check 513 999 lower_1.csv lower_bands_1.csv 1
tight_rows check lower_bands_1.csv cut_1.csv cut_bands_1.csv --minimum
tight_rows check complete_6.csv frontier_1.csv complete_7.csv --minimum --all
tight_rows check complete_6.csv frontier_2.csv augmented_2.csv --minimum --all
tight_rows check complete_9.csv frontier_3.csv fronted_3.csv --minimum --all
mixture_audit thin_1.csv twin_1.csv target_1.csv front_1.csv
mixture_audit tail_1.csv gap_1.csv tight_1.csv min_1.csv
mixture_audit center_1.csv short_1.csv offset_1.csv
mixture_audit large_1.csv lower_1.csv cut_1.csv
mixture_audit frontier_1.csv frontier_2.csv frontier_3.csv
strata_audit water
sequence_audit small
regression_audit algebra
"""


# Each element is (name of family, label, table used as the replay baseline).
# The left column is the first union into which the batch was incorporated.
BATCHES={
    13:'s6:12 s7:12 s8:12',14:'s5:12',15:'q1:13 q2:13 q3:13',
    16:'q5:14 q6:14',17:'q7:16 q8:16 q9:16',
    18:'r1:17 r2:17 r3:17 r4:17 r5:17',
    19:'b1:18 b2:18 b3:18 b4:18',20:'r7:18 r8:18 r9:18',
    21:'r11:18 r12:18 b6:20',22:'r14:21 r15:21 b7:21 t1:21',
    23:'single1:22 single2:22 single3:22 single5:22 single7:22',
    24:'single6:22',25:'single4:22',26:'single9:23 slide2:25',
    27:'single10:23 slide4:25',28:'slide1:25 slide3:25 slide5:26 slide6:27',
    29:'slide7:28 slide8:28 pair1:28',30:'slide9:28 pairx2:29',
    31:'slide10:29 pairx3:29',32:'pairx4:30',33:'pairx5:31 pairx6:31',
    34:'pairx7:31 pairx8:32',35:'pairx9:33 pairk2:34',36:'pairx10:34',
    37:'pairx12:35 pairx13:36',38:'pairx14:37',39:'pairx15:37',
    40:'pairx16:37',41:'pairx17:38',42:'pairw1:40',43:'pairw2:42',
    44:'pairv2:42',45:'pairv6:44 pairv7:44',46:'pairv8:45',47:'pairb2:45',
    48:'pairb3:47'
}


def csvname(key):
    return PREFIX+key+'.csv'


def contents(top):
    assert 23<=top<=max(BATCHES)
    files=set()
    tasks=[]
    def command(name,*args):
        cmd=[PREFIX+name+'.py',*[PREFIX+x if x.endswith('.csv') else x for x in args]]
        assert cmd not in tasks
        tasks.append(cmd)
        files.update(x for x in cmd if x.endswith(('.csv','.py')))
    for line in INITIAL.strip().splitlines():
        command(*line.split())
    unions={
        1:['gapped_1','tightened_1'],3:['complete_2','centered_1'],
        6:['complete_5','cut_bands_1'],8:['complete_7','augmented_2'],
        9:['atomic_bands_3','atomic_bands_4','atomic_bands_6'],
        10:['fronted_3','atomic_bands_5','pair_rank_bands_1'],
        11:['complete_10','pair_rank_bands_2'],12:['complete_11','atomic_bands_7','atomic_bands_8']
    }
    for j,src in [(3,'shapes_1'),(4,'shapes_1'),(5,'viable_2'),(6,'extra_1'),
                  (7,'viable_3'),(8,'viable_3')]:
        prior='complete_8.csv' if j<=6 else 'fronted_3.csv'
        flags=['--joint'] if j>=5 else []
        row,dual,bands=(f'atomic_{k}_{j}.csv' for k in ('rows','duals','bands'))
        command('atomic_rows','check',prior,row,dual,bands,*flags)
        command('atomic_audit',f'atomic_{src}.csv',dual,*flags)
        command('mixture_audit',row)
    for j,s in [(1,'direct'),(2,'joint')]:
        command('pair_rank_rows','check','fronted_3.csv',f'pair_rank_{s}_1.csv',
                *(f'pair_rank_{k}_{j}.csv' for k in ('rows','duals','bands')))
    command('atomic_audit','atomic_shapes_1.csv','pair_rank_duals_2.csv','--joint')
    extra=[]
    for i in range(13,top+1):
        unions[i]=[f'complete_{i-1}']
        for spec in BATCHES[i].split():
            tag,base=spec.split(':')
            assert int(base)<i
            old=f'complete_{base}.csv'
            if tag.startswith(('single','slide','pair')):
                family,idx='regression',tag
                script='single_rows' if tag.startswith('single') else 'slide' if tag.startswith('slide') else 'pair_rows'
                command(script,'check',old,idx)
                command(script,'audit',old,idx)
                extra.append(idx)
            else:
                family={'s':'strata','q':'sequence','b':'branch','r':'regression','t':'turn'}[tag[0]]
                idx=tag[1:]
                if family=='turn':
                    command('turn_regression','check',old,idx)
                    command('turn_regression','audit',old,idx)
                else:
                    command(family if family=='branch' else family+'_rows','check',old,idx)
                    command(family+'_audit',idx)
            if family not in ('branch','turn'):
                command('mixture_audit',f'{family}_rows_{idx}.csv')
                files.add(f'{PREFIX}{family}_profiles_{idx}.json')
            ext='jsonl' if family=='turn' else 'csv'
            files.add(f'{PREFIX}{family}_rows_{idx}.{ext}')
            files.add(csvname(f'{family}_duals_{idx}'))
            unions[i].append(f'{family}_bands_{idx}')
    command('single_audit',*extra)
    for script,prefixes in [('count_dp_audit',('pairk','pairv','pairb')),
                            ('water_clipped_audit',('pairw','pairv','pairb')),
                            ('second_count_audit',('pairb',))]:
        labels=[x for x in extra if x.startswith(prefixes)]
        if labels:command(script,*labels)
    for i,src in unions.items():
        files.add(csvname(f'complete_{i}'))
        files.update(map(csvname,src))
    pending=[f for f in files if f.endswith('.py')]
    imports=set()
    while pending:
        source=pending.pop()
        for node in ast.walk(ast.parse(Path(source).read_text(encoding='utf-8-sig'))):
            if isinstance(node,ast.ImportFrom):names=[node.module]
            elif isinstance(node,ast.Import):names=[x.name for x in node.names]
            else:continue
            for name in names:
                if not name:continue
                f=name+'.py'
                if f in files:continue
                if not Path(f).is_file():
                    imports.add(name.split('.')[0])
                    continue
                files.add(f)
                pending.append(f)
    dependencies=sorted(imports-getattr(sys,'stdlib_module_names',set()))
    return sorted(files),tasks,unions,dependencies


def union_check(top,unions):
    """Recompute every nontrivial union, including all unbounded intervals."""
    def bands(key):
        with open(csvname(key),encoding='ascii') as stream:
            rows=csv.reader(stream)
            next(rows)
            return [(int(d),int(a),int(b) if b else None) for d,a,b in rows]
    def compact(rows):
        out=[]
        for d,a,b in sorted(rows,key=lambda r:r[:2]):
            assert b is None or b>=a
            if not out or d!=out[-1][0] or (out[-1][2] is not None and a>out[-1][2]+1):
                out.append([d,a,b])
            elif b is None or out[-1][2] is None:out[-1][2]=None
            else:out[-1][2]=max(b,out[-1][2])
        return [tuple(row) for row in out]
    for i,sources in unions.items():
        rebuilt=compact(row for src in sources for row in bands(src))
        assert rebuilt==bands(f'complete_{i}'),(i,sources)
    prior=[]
    for i in range(1,top+1):
        table=bands(f'complete_{i}')
        assert compact(prior+table)==table,i
        prior=table
    return {'tables':top,'unions':len(unions),'bands':len(prior),'tails':sum(b is None for _,_,b in prior)}


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def pack(num,top):
    files,tasks,unions,dependencies=contents(top)
    missing=[f for f in files if not Path(f).is_file()]
    assert not missing,missing
    stats=union_check(top,unions)
    print('Dependencies',dependencies,flush=True)
    print('PASS canonical unions',stats,flush=True)
    archive=f'{PREFIX}replay_bundle_{num}.zip'
    manifest={'top':top,'files':{f:sha(Path(f).read_bytes()) for f in files},
              'tasks':tasks,'unions':unions,'stats':stats}
    with ZipFile(archive,'x',compression=ZIP_DEFLATED,compresslevel=6) as zip:
        zip.write(__file__,'__main__.py')
        for f in files:zip.write(f)
        zip.writestr('manifest.json',json.dumps(manifest,sort_keys=True,separators=(',',':')))
    print('Packed',archive,len(tasks),'commands',len(files),'files',Path(archive).stat().st_size)


def run(archive,jobs,indices):
    digest=sha(Path(archive).read_bytes())
    env={**os.environ,'MKL_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1',
         'PYTHONNOUSERSITE':'1','PYTHONHASHSEED':'0'}
    with TemporaryDirectory(prefix='bridge_',dir='.') as tmp:
        with ZipFile(archive) as zip:
            manifest=json.loads(zip.read('manifest.json'))
            for f,h in manifest['files'].items():
                assert f==Path(f).name
                data=zip.read(f)
                assert sha(data)==h
                Path(tmp,f).write_bytes(data)
        work=Path(tmp).resolve()
        previous=Path.cwd()
        os.chdir(work)
        try:
            assert union_check(manifest['top'],manifest['unions'])==manifest['stats']
        finally:os.chdir(previous)
        commands=manifest['tasks']
        keys=indices if indices else list(range(len(commands)))
        assert len(keys)==len(set(keys)) and all(0<=k<len(commands) for k in keys)
        print('REPLAY',digest,len(keys),len(commands),manifest['stats'],sys.version.replace('\n',' '),flush=True)
        if jobs==0:
            print('PASS manifest and exact unions',flush=True)
            return
        def one(i):
            t=time.monotonic()
            proc=subprocess.run([sys.executable,'-B',*commands[i]],cwd=work,env=env,stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT,text=True,encoding='utf8',errors='replace')
            lines=proc.stdout.splitlines()
            passed=[s for s in lines if s.startswith('PASS')]
            ok=proc.returncode==0 and bool(passed)
            return {'id':i,'ok':ok,'code':proc.returncode,'seconds':round(time.monotonic()-t,3),
                    'cmd':commands[i],'output':passed if ok else lines[-32:]}
        failed=[]
        with ThreadPoolExecutor(jobs) as pool:
            futures=[pool.submit(one,k) for k in keys]
            for future in as_completed(futures):
                out=future.result()
                print(json.dumps(out,ensure_ascii=True,separators=(',',':')),flush=True)
                if not out['ok']:failed.append(out['id'])
        for f,h in manifest['files'].items():assert sha((work/f).read_bytes())==h
        print('FINISH',digest,len(keys),'failed',sorted(failed),flush=True)
        if failed:raise SystemExit(1)


def verify(archive,logs):
    digest=sha(Path(archive).read_bytes())
    with ZipFile(archive) as zip:
        manifest=json.loads(zip.read('manifest.json'))
        for f,h in manifest['files'].items():
            assert sha(zip.read(f))==sha(Path(f).read_bytes())==h,f
    assert union_check(manifest['top'],manifest['unions'])==manifest['stats']
    tasks=manifest['tasks']
    good=set()
    for filename in logs:
        lines=Path(filename).read_text(encoding='utf-8-sig').splitlines()
        assert lines[0].split()[:2]==['REPLAY',digest] and lines[-1].split()[:2]==['FINISH',digest]
        assert int(lines[0].split()[3])==len(tasks)
        seen=set()
        for line in lines[1:-1]:
            row=json.loads(line)
            i=row['id']
            assert i not in seen and 0<=i<len(tasks) and row['cmd']==tasks[i]
            seen.add(i)
            if row['ok']:
                assert row['code']==0 and row['output'] and all(x.startswith('PASS') for x in row['output'])
                good.add(i)
            else:print('FAIL',i,row['cmd'],row['output'][-5:])
        assert len(seen)==int(lines[0].split()[2])==int(lines[-1].split()[2])
    missing=sorted(set(range(len(tasks)))-good)
    assert not missing,missing
    print('PASS replay logs',digest,len(good),'commands',len(manifest['files']),'matching files',manifest['stats'])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    if sys.argv[1]=='pack':pack(sys.argv[2],int(sys.argv[3]))
    elif sys.argv[1]=='verify':verify(sys.argv[2],sys.argv[3:])
    else:run(sys.argv[0],int(sys.argv[1]),list(map(int,sys.argv[2:])))
