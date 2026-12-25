"""Join R4-R7 axis records to their centered-subset small-variance checks.

python -B review_centered_bridge.py check review_centered_bridge1.json
python -B -u review_centered_bridge.py replay review_centered_bridge1.json [job ...]
No job selection replays every current arithmetic job, never the old prefix rule.
"""
import ast
import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from os import chdir
from pathlib import Path
from subprocess import run
from review_band4_bridge import PAIRS,leaf,lines,one,replay
from review_band4_cover import branch
from review_band4_replay import clean
from review_bridge_receipts import inspect
from review_centered_fixed import expected
from review_centered_upper import constants,cases


ORIGINAL=('review_band4_bridge1.json','review_band67_bridge1.json')
RECEIPTS='review_bridge_receipts2.log'
LOWER=('review_band45_noprefix2.log','review_band45_noprefixF2.log')
UPPER=('review_centered_upper2.log','review_centered_upperF2.log')
TARGETS=['155,35']+[f'{d},{n}' for d,n in PAIRS]+['full']
LOWER_CMD=['review_band45_noprefix.py',*TARGETS]
UPPER_CMD=['review_centered_upper.py']


def load(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def normalize(rows):
    return [s.replace('correction mpq ','correction Fraction ') for s in clean(rows)]


def value(row):
    prefix='outward millionths '
    assert row.startswith(prefix)
    obj=ast.literal_eval(row[len(prefix):])
    assert isinstance(obj,dict) and all(type(v) is int for v in obj.values())
    return obj


def lower():
    raw,other=map(lines,LOWER)
    assert raw[0]=='centered subset without prefix correction mpq .179'
    assert other[0]=='centered subset without prefix correction Fraction .179'
    assert normalize(raw)==normalize(other)
    assert len(raw)==55 and raw[-1]==f'completed without prefix 9 of 9 {TARGETS}'
    out={}
    for j,key in enumerate(TARGETS):
        rows=raw[1+6*j:1+6*(j+1)]
        if key=='full':
            assert rows.pop()==raw[-1] and len(rows)==5
            base=lines('review_band5_small1.log')
            assert clean(rows[:3])==clean(base[:3])
            region=(F(5),F(6),F('.787'),F('.856'))
        else:
            d,n=map(int,key.split(','))
            fields=one(rows,'target ').split()
            assert tuple(map(int,fields[:2]))==(d,n)
            r,s,x,z,b,t,E=map(F,fields[2:])
            assert r**3<=d<s**3 and (x*n)**3<=d*d<=(z*n)**3 and E>=(1-b)*s
            assert s-r==F('.0001') and 4<=r<6 and F('.78')<=x<z<=F('.94')
            branch(d,n,b,t)
            one(rows,f'PASS preliminary {d} {n} ')
            assert leaf(one(rows,f'PASS fixed water ({d}, {n}) ').split(),45,'length')[-1]==2
            region=r,s,x,z
            if (d,n) in PAIRS:
                ref=expected((d,n))[2]
                i=ref.index(rows[0])
                assert ref[i:i+6]==clean(rows)
                base=lines(f'review_band4_remote_{d}_{n}_1.log')
            else:
                # This extra check is not an independent axis proof.
                assert (d,n)==(155,35)
                base=None
        p=value(rows[-3])
        q=value(rows[-1])
        assert p['tau']*2<10**6 and q['T0']>=10**6
        assert 0<q['M/T']<10**6 and 0<q['ratio']<10**6 and 0<q['W/D']<832000
        pars=one(rows,'PASS small ').split()
        assert tuple(map(F,pars[:7]))==(*region,F('.179'),F('.185'),F('.29'))
        assert pars[7]=='e' and 0<F(pars[8])<=F('.625')
        assert pars[-4::2]==['k','H'] and F(pars[-3])==F('.208') and F(pars[-1])>=1
        nleaf,excluded,depth,vol=leaf(pars[9:-4],54,'volume')
        r,s,x,z=region
        t0=2-vol/((1/r-1/s)*(z-x)*F('10.5'))
        assert 0<t0<2 and (t0*10**6)//1==p['T']
        if base:
            old=one(base,'PASS small ').split()
            assert old[:4]==pars[:4] and old[4]=='4/25' and old[5:9]==pars[5:9]
            assert old[-5:]==pars[-5:]
        if key=='full':
            assert (nleaf,excluded,depth,vol)==(1031,161,26,F(1449,40000))
            assert q['T0']>=1914821 and p['H']*5>=1388100 and q['ratio']<=998731
        out[key]=[nleaf,excluded,depth,str(vol),q['T0'],q['ratio']]
        print('PASS centered small',key,'leaves',nleaf,'T0',q['T0'],'ratio',q['ratio'])
    return out


def upper():
    calc=StringIO()
    with redirect_stdout(calc):constants()
    want=calc.getvalue().splitlines()
    tests=cases()
    for band,(cmd,ref) in tests.items():
        stable=clean(ref)
        want+=[f"BEGIN no prefix {band} python -B -u {' '.join(cmd)}",*stable,
               f'PASS no prefix {band} stable lines {len(stable)}']
    want.append(f'PASS no prefix upper {len(tests)} {list(tests)}')
    for path in UPPER:
        assert lines(path)==want,path
    print('PASS upper no-prefix references',list(tests),'stable lines',len(want))


def receipt(pair):
    d,n=pair
    key,cmd,reference=expected(pair)
    src=f'review_band4_centered_replay_{d}_{n}.log'
    wanted=[f"BEGIN centered {key} nominal .179 {' '.join(cmd)}",
            f'PASS centered {key} stable lines {len(reference)}',
            f'PASS centered fixed 1 {[pair]}']
    assert lines(src)==wanted,src
    print('PASS fixed replacement',key,'stable lines',len(reference))
    return src,['review_centered_fixed.py',f'{d},{n}']


def baseline():
    checks=StringIO()
    with redirect_stdout(checks):
        stats=[inspect(p) for p in ORIGINAL]
        assert stats==[(12,503),(14,147)]
        print('PASS receipts 2 manifests 26 jobs 650 stable lines')
    assert checks.getvalue().splitlines()==lines(RECEIPTS)
    print('PASS original manifests and replay receipts',stats)
    return [load(path) for path in ORIGINAL]


def bundle():
    first,second=baseline()
    low=lower()
    upper()
    files={*ORIGINAL,RECEIPTS,*LOWER,*UPPER,'review_local_small1.log',
           'review_local_small10_2.log','review_local_small.py',
           'review_bridge_receipts.py','review_centered_fixed.py',
           'review_centered_upper.py','review_band45_noprefix.py',Path(__file__).name}
    jobs={'lower':[LOWER[0],LOWER_CMD],'upper':[UPPER[0],UPPER_CMD]}
    for idx,(root,old) in enumerate(zip(('review_band4_bridge','review_band67_bridge'),
                                         (first,second),strict=True)):
        files.update(old['files'])
        for key,(src,cmd) in old['jobs'].items():
            files.add(f'{root}_replay_{key}.log')
            if key.endswith('-small'):
                assert key in ('R5-small','R6-small','R7-small')
                continue  # Replaced by the lower or upper batch.
            if key.startswith('fixed-'):
                assert idx==0
                src,cmd=receipt(tuple(map(int,key.split('-')[1:])))
                files.add(src)
            assert key not in jobs
            jobs[key]=[src,cmd]
    assert len(jobs)==25 and sum(k.startswith('fixed-') for k in jobs)==7
    assert first['additions']==[list(p) for p in sorted(((155,35),*PAIRS))]
    assert len(second['cells'])==len(set(map(tuple,second['cells'])))==489
    assert sum(216<=d<343 for d,n in second['cells'])==151
    assert sum(343<=d<512 for d,n in second['cells'])==338
    # All local imports, including imports inside a function, must be covered.
    for src in files:
        assert Path(src).name==src and Path(src).is_file()
        if not src.endswith('.py'):continue
        for node in ast.walk(ast.parse(Path(src).read_text(encoding='utf-8-sig'))):
            names=[]
            if isinstance(node,ast.ImportFrom) and node.module:names.append(node.module)
            if isinstance(node,ast.Import):names.extend(m.name for m in node.names)
            for k in names:
                if Path(k+'.py').is_file():assert k+'.py' in files,(src,k)
    hashes={k:sha256(Path(k).read_bytes()).hexdigest() for k in sorted(files)}
    return {'jobs':jobs,'small':low,'v18':first['additions'],
            'R67':second['cells'],'files':hashes}


def recalc(name,job):
    if name!='lower':
        replay(name,job)
        return
    src,cmd=job
    print('BEGIN replay',name,'python -B -u',' '.join(cmd),flush=True)
    fresh=run([sys.executable,'-B','-u',*cmd],capture_output=True,encoding='utf-8')
    if fresh.returncode or fresh.stderr:
        raise RuntimeError(fresh.stdout[-1000:]+fresh.stderr[-1000:])
    current=normalize(fresh.stdout.splitlines())
    assert current==normalize(lines(src))
    print('PASS replay',name,'stable lines',len(current),flush=True)


def main(mode,manifest,*selected):
    assert mode in ('freeze','check','replay') and (mode=='replay' or not selected)
    chdir(Path(__file__).resolve().parent)
    assert Path(manifest).name==manifest
    if mode!='freeze':
        frozen=load(manifest)
        for path,digest in frozen['files'].items():
            assert Path(path).name==path and sha256(Path(path).read_bytes()).hexdigest()==digest,path
    data=bundle()
    if mode=='freeze':
        with open(manifest,'x',encoding='utf-8',newline='\n') as dst:
            json.dump(data,dst,indent=2)
            dst.write('\n')
    else:assert data==frozen
    jobs=data['jobs']
    print('PASS centered',mode if mode!='replay' else 'preflight',manifest,
          'files',len(data['files']),'jobs',len(jobs),'v18',len(data['v18']),
          'R6',151,'R7',338,flush=True)
    if mode=='replay':
        names=list(selected or jobs)
        assert len(names)==len(set(names)) and all(k in jobs for k in names)
        for name in names:recalc(name,jobs[name])
        print('PASS centered arithmetic',len(names),names,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main(*sys.argv[1:])
