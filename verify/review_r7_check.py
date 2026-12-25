"""Recompute prerequisites and compare or replay the paired R7 rectangles."""
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from inspect import getsource
from io import StringIO
import json
import os
from pathlib import Path
import re
from subprocess import run
import sys
import review_r7_cover as cover
import review_r7_pre as pre
from review_r8_slope import imports


def source_checks():
    from review_r8_check import source_checks as previous
    from review_r7_continuous import parameters
    from review_r7_low import ratio
    from review_band5_weight import ratio as ref
    from review_band7_axis import parameters as old
    previous()
    assert getsource(ratio)==getsource(ref).replace(
        '    Htop=sqrt(','    Htop=sqrt(g.Utop*g.tup*g.ChiHi) if not g.stx else sqrt(')
    changed=getsource(old).replace('    q=g.etaR**2/(g.U*g.stx)\n    au=(sqrt(1+q)-1)/2',
        "    L=g.etaR*sqrt(p['Tup']/g.U)\n"
        '    chi=max(g.ChiLo,min(g.ChiHi,L*L/4))\n'
        '    au=up(L*sqrt(chi)-chi)\n'
        '    if g.stx:au=min(au,(sqrt(1+g.etaR**2/(g.U*g.stx))-1)/2)')
    changed=changed.replace('assert g.stx>=g.half and g.ChiLo>0',
        "assert 0<=g.stx<g.stz<=F('.823') and 0<g.ChiLo<=g.ChiHi and g.e>0")
    assert changed==getsource(parameters)
    print('PASS R7 parameter and one-sided edge source checks')


def local():
    from anchor_rational import F
    out=StringIO()
    with redirect_stdout(out):pre.run()
    default=cover.log.lines('review_r7_pre1.log')
    fraction=cover.log.lines('review_r7_preF1.log')
    assert out.getvalue().splitlines()==(fraction if F is Fraction else default)
    assert default[0].replace('mpq','Fraction')==fraction[0] and default[1:]==fraction[1:]
    print('PASS R7 preliminary, small variance without prefix, onset and upper exclusion')


def freeze_inputs():
    local()
    source_checks()
    rows,files,data,stats=cover.audit()
    assert stats==[197687,14797,68495,6444,1000000,185856,53895,47729]
    files.update(imports(Path(__file__).name,'review_r7_continuous.py','review_r7_low.py'))
    files.update(('review_r7_pre1.log','review_r7_preF1.log','review_band7_small1.log',
                  'review_band7_smallF1.log'))
    jobs=[]
    for name in sorted(files):
        if not name.startswith('shm_r7_') or not name.endswith('.json'):continue
        recipe=json.loads(Path(name).read_text(encoding='utf-8'))
        assert set(recipe['files'])<=files
        for path,params in recipe['jobs']:
            if path in files:jobs.append([path,params])
    assert len(jobs)==104 and len(set(path for path,params in jobs))==104
    assert not any(name.endswith('.csv') or Path(name).name!=name for name in files)
    hashes={name:sha256(Path(name).read_bytes()).hexdigest() for name in sorted(files)}
    doc=dict(rows={k:list(t) for k,t in rows.items()},totals=stats,jobs=jobs,files=hashes)
    return doc,data


def replay(rows,data,keys):
    from anchor_rational import F
    keys=keys or list(rows)
    assert len(keys)==len(set(keys)) and set(keys)<=set(rows)
    mode='1' if F is Fraction else 'default'
    for key in keys:
        batch,script,spec=rows[key]
        args=[sys.executable,'-B','-u',script,mode,key,*spec]
        result=run(args,check=True,capture_output=True,text=True,encoding='utf-8',
                   env={**os.environ,'PYTHONUTF8':'1'})
        assert not result.stderr
        lines=[re.sub(r'mpz\((-?\d+)\)',r'\1',s) for s in result.stdout.splitlines()]
        got=cover.log.parse(key,spec,lines,F.__name__)
        assert got==data[key],key
        print('PASS R7 fresh arithmetic',key,flush=True)
    print('PASS R7 fresh rectangles',len(keys),F.__name__)


def main(mode,path,*keys):
    assert mode in ('freeze','check','replay') and Path(path).name==path
    os.chdir(Path(__file__).resolve().parent)
    doc,data=freeze_inputs()
    if mode=='freeze':
        assert not keys
        with open(path,'x',encoding='utf-8',newline='\n') as dst:
            json.dump(doc,dst,indent=1)
            dst.write('\n')
    else:
        assert doc==json.loads(Path(path).read_text(encoding='utf-8'))
        if mode=='check':assert not keys
    print('PASS R7',mode if mode!='replay' else 'preflight',path,'files',len(doc['files']),
          'receipts',len(doc['jobs']),'no finite CSV',flush=True)
    if mode=='replay':replay(doc['rows'],data,keys)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main(*sys.argv[1:])
