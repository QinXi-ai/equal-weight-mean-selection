"""Cross-check or fully replay the fixed R4 and R5 bridge from a frozen manifest.

Use "check manifest.json" for integrity, parameters, volumes and sets, or
"replay manifest.json [job ...]" for a fresh arithmetic verification.
"""
import ast
from csv import reader
from fractions import Fraction as F
from hashlib import sha256
from json import dump,load
from os import chdir
from pathlib import Path
from subprocess import run
from sys import argv,executable
from review_band4_replay import clean,one,command
from review_band4_cover import record as fixed,leaf
from review_joint_cover import record as sector


BASE='remaining_v18.csv'
TABLE='review_band5_joint4.csv'
FIXED='review_band4_cover2.csv'
ARCHIVE='remaining_v4.csv'
HISTORIC='finite_bridge_complete_25.csv'
MANDATORY=('review_band5_probe14.log','review_band5_small1.log')
GRIDS={6:(8,50000),9:(8,40000),8:(8,46000),11:(8,52000)}
PAIRS=((121,29),(127,30),(132,31),(138,32),(144,33),(150,34),(156,35))


def intervals(path):
    with open(path,encoding='utf-8-sig',newline='') as src:
        r=reader(src)
        assert next(r)==['d','lo','hi_empty_means_infinity']
        for d,l,h in r:
            yield int(d),int(l),int(h) if h else None


def cells(path,l=0,r=216):
    out=set()
    for d,a,b in intervals(path):
        if not l<=d<r:continue
        assert a>0 and b is not None and b>=a
        row={(d,n) for n in range(a,b+1)}
        assert out.isdisjoint(row)
        out.update(row)
    return out


def lines(path):
    result=Path(path).read_text(encoding='utf-8-sig').splitlines()
    assert result and not any(mark in row for row in result for mark in ('FAIL','Traceback','Error'))
    return result


def whole():
    p,s=map(lines,MANDATORY)
    assert s[:len(p)]==p and len(s)==len(p)+2
    one(p,'PASS preliminary 5-6 restricted ')
    profile=one(p,'PASS profile ').split()
    R,S,x,z,width=map(F,profile[:5])
    assert (R,S,x,z,width)==(5,6,F('.787'),F('.856'),F('.025'))
    v=leaf(profile[5:],57,'volume')
    assert v[-1]==2*(1/R-1/S)*(z-x)
    c=ast.literal_eval(one(p,'outward millionths '))
    assert c['scale']==5000000 and c['defect']<=566098 and c['H']*5>=1388100
    assert c['T']==500000 and c['x']==787000 and c['z']==856000
    small=one(s,'PASS small ').split()
    assert tuple(map(F,small[:7]))==(R,S,x,z,F('.16'),F('.185'),F('.29'))
    assert small[7]=='e' and 0<F(small[8])<=F('.625')
    u=leaf(small[9:-4],54,'volume')
    assert u[-1]==(1/R-1/S)*(z-x)*F('1.5')*F('10.5')
    assert small[-4::2]==['k','H'] and F(small[-3])==F('.208') and F(small[-1])>=F('1.3881')
    q=ast.literal_eval(one(s[len(p):],'outward millionths '))
    assert q['T0']>=1690000 and 0<q['M/T']<=10**6 and 0<q['ratio']<=10**6
    print('PASS R5 full preliminary, profile and small',v[0],u[0],q['ratio'])
    return ['review_band5_small.py','5','6','.787','.856','.025','.16']


def jobs(extra):
    jobs={'R5-small':(MANDATORY[1],whole())}
    initial=cells(BASE)
    assert len(initial)==47 and all(45<=d<=156 for d,n in initial)
    original=cells(ARCHIVE,125,216)
    for d,l,h in intervals(HISTORIC):
        if 125<=d<216:
            original-={(i,n) for i,n in original if i==d and l<=n and (h is None or n<=h)}
    assert len(original)==91
    union=set()
    for j,(n,limit) in GRIDS.items():
        path=f'review_band5_axis_grid{j}.log'
        parts,meta=sector(path,5)
        R,S,x,z=parts
        src=lines(path)
        width,cut,fall=map(F,one(src,'BEGIN axis ').split()[4:7])
        assert (cut,fall)==(F('.185'),F('.29'))
        assert one(src,'joint subdivision with signed shift ').split()==[str(n),'R5']
        name='integer' if j==6 else 'plan'
        if name=='plan':assert 'ranked triangle vertices' in src
        task=[f'review_band5_{name}.py','5',str(n),*map(str,(R,S,x,z,width,cut,fall,64,limit)),'mean']
        jobs[f'R5-grid{j}']=(path,task)
        here={(d,k) for d,k in original if R**3<=d<=S**3 and (k*x)**3<=d*d<=(k*z)**3}
        assert here and union.isdisjoint(here)
        union|=here
        print('PASS R5 grid',j,'profile',meta[0],'axis',meta[3],'historic',len(here),'ratio',meta[-1])
    assert len(union)==26 and cells(TABLE)==union
    basefixed=set()
    for path in [f'review_band4_remote_{d}_{n}_1.log' for d,n in PAIRS]+list(extra):
        assert Path(path).name==path and path.startswith('review_band4_') and path.endswith('.log')
        pair,meta=fixed(path)
        src=lines(path)
        args=command(path,src)
        assert pair not in basefixed
        if path in extra:assert pair in initial and pair not in PAIRS and pair[0]<125
        basefixed.add(pair)
        jobs[f'fixed-{pair[0]}-{pair[1]}']=(path,args)
        print('PASS fixed',*pair,'profile',meta[0][0],'small',meta[1][0],'axis',meta[2][0],
              'ratios',*meta[-2:])
    assert cells(FIXED)==set(PAIRS)==basefixed.intersection(PAIRS)
    high={(d,n) for d,n in initial if d>=125}
    assert len(high)==7 and len(high&union)==3 and len(high&(basefixed-union))==4
    assert not high-(union|basefixed)
    assert (121,29) in initial&basefixed
    proved=initial&(union|basefixed)
    print('PASS v18 R5',len(high),'remaining',0,'unique v18 additions',len(proved),sorted(proved))
    print('R4 residual from these sources only',sorted(p for p in initial-proved if 64<=p[0]<125))
    return jobs,proved


def sources(tasks):
    files={BASE,TABLE,FIXED,ARCHIVE,HISTORIC,*MANDATORY,'review_signs_128_v1.jsonl'}
    todo=[Path(__file__).name]
    for name,args in tasks.values():
        files.add(name)
        todo.append(args[0])
    while todo:
        name=todo.pop()
        if name in files:continue
        path=Path(name)
        assert path.is_file() and path.name==name
        files.add(name)
        for node in ast.walk(ast.parse(path.read_text(encoding='utf-8-sig'))):
            modules=[]
            if isinstance(node,ast.ImportFrom) and node.module:modules.append(node.module)
            if isinstance(node,ast.Import):modules.extend(m.name for m in node.names)
            todo.extend(m+'.py' for m in modules if Path(m+'.py').is_file())
    return {p:sha256(Path(p).read_bytes()).hexdigest() for p in sorted(files)}


def bundle(extra):
    tasks,proved=jobs(extra)
    return dict(extra=list(extra),jobs={k:list(v) for k,v in tasks.items()},
                additions=[list(p) for p in sorted(proved)],files=sources(tasks))


def replay(job,data):
    path,args=data
    print('BEGIN replay',job,'python -B -u',' '.join(args),flush=True)
    result=run([executable,'-B','-u',*args],capture_output=True,encoding='utf-8')
    if result.returncode or result.stderr:
        raise RuntimeError(result.stdout[-1000:]+result.stderr[-1000:])
    before=clean(lines(path))
    now=clean(result.stdout.splitlines())
    if now!=before:
        for a,b in zip(before,now):
            if a!=b:raise ValueError((job,a,b))
        raise ValueError((job,len(before),len(now)))
    print('PASS replay',job,'stable lines',len(now),flush=True)


def main(mode,manifest,*args):
    assert mode in ('freeze','check','replay')
    chdir(Path(__file__).resolve().parent)
    if mode=='freeze':
        data=bundle(args)
        with open(manifest,'x',encoding='utf-8',newline='\n') as f:
            dump(data,f,indent=2)
            f.write('\n')
    else:
        with open(manifest,encoding='utf-8') as f:frozen=load(f)
        data=bundle(frozen['extra'])
        if data!=frozen:
            drift=[p for p in set(data['files'])|set(frozen['files'])
                   if data['files'].get(p)!=frozen['files'].get(p)]
            raise ValueError(('Manifest mismatch',sorted(drift)))
        if mode=='check':assert not args
    print('PASS',mode if mode!='replay' else 'preflight',manifest,
          'files',len(data['files']),'jobs',len(data['jobs']),flush=True)
    if mode=='replay':
        names=list(args or data['jobs'])
        assert len(set(names))==len(names) and all(k in data['jobs'] for k in names)
        for k in names:replay(k,data['jobs'][k])
        print('PASS full requested replay',len(names),names)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main(*argv[1:])
