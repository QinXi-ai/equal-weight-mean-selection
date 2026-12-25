"""Freeze, verify or replay the R8 continuous cover, without finite tables."""
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from inspect import getsource
from io import StringIO
import json
from os import chdir
from pathlib import Path
import re
import sys
from textwrap import dedent
import review_r8_records as records
from review_r8_slope import imports


def local():
    import review_peel
    import review_local_mass as m
    import review_local_small10 as s
    def no_prefix(*args,**kwargs):raise AssertionError('Only the total-mass inequality is used')
    old=review_peel.prefix
    out=StringIO()
    try:
        review_peel.prefix=no_prefix
        with redirect_stdout(out):
            m.verify(8)
            s.verify(8)
    finally:review_peel.prefix=old
    result=out.getvalue().splitlines()
    assert result[:2]==records.lines('shm_high1_12_review_local_mass.log')[:2]
    assert result[2:]==records.lines('review_local_small10_2.log')[4:6]
    print('PASS R8 preliminary water and no-prefix small variance, leaves 621 and 1084')


def source_checks():
    import guard_axis_shift as g
    import review_band5_signed as layer
    import review_r8_zero as zero
    import review_r8_signed as signed
    import review_r8_exact as exact
    ref=getsource(g.geometry_slices)
    assert ref.count('0<stx<=stz')==1
    ref=ref.replace('0<stx<=stz','stx==0<stz')
    ref=ref.replace('    global feed\n','').replace('feed','g.feed')
    ref=ref.replace('tr=min(tup/Re**2,(1-p0)/stx)','tr=tup/Re**2')
    ref=ref.replace('t=min(tr,max(tl,1/(2*stx)))','t=tr')
    actual=getsource(zero.geometry_slices).splitlines(True)
    assert actual[2].startswith('    from guard_axis_shift import (') and actual[4].strip().endswith('top_total)')
    assert ref==''.join(actual[:2]+actual[5:])
    ref=dedent(getsource(layer.Post.after))
    assert ref.count('Hp=sqrt(')==1
    assert getsource(signed.after)==ref.replace('Hp=sqrt(','Hp=sqrt(Up*Tp*g.ChiHi) if not g.stx else sqrt(')
    assert getsource(exact.verify)==getsource(g.verify).replace('maxima.get(k,0)','maxima.get(k,F(0))')
    print('PASS R8 zero-endpoint feedback, signed H bound and rational maximum source comparisons')


def bundle(changes):
    from review_r8_focus import HARD
    assert sorted(changes)==sorted(HARD)
    local()
    source_checks()
    files,rows,data,stats=records.audit(changes=changes)
    assert stats==[101682,6911,96308,7646,1000000]
    ts=[tuple(map(int,records.lines(f'shm_r8_tprofile_default_{k}.log')[-1].split()[-3:]))
        for k in HARD]
    assert tuple(map(sum,zip(*ts)))==(9911,3550,2677)
    files.update(imports(Path(__file__).name,'review_r8_parallel.py'))
    files.update(('shm_high1_12_review_local_mass.log','review_local_small10_2.log',
                  'shm_r8_tprofile1.json','shm_r8_exactf1.json','shm_r8_verified1.json'))
    part=json.loads(Path('shm_r8_tprofile1.json').read_text(encoding='utf-8'))
    assert part['jobs']==[[f'shm_r8_tprofile_fraction_{k}.log',['review_r8_parallel.py','4',k]] for k in HARD]+[
        [f'shm_r8_tprofile_default_{k}.log',['review_r8_tprofile.py','default',k]] for k in HARD]
    assert set(part['files'])<=files
    for name,base,cmd,keys in (
            ('shm_r8_exactf1.json','exact','review_r8_exact.py',[k for k in records.REPAIRS if k not in HARD]),
            ('shm_r8_verified1.json','verified','review_r8_verified.py',records.done())):
        recipe=json.loads(Path(name).read_text(encoding='utf-8'))
        assert set(recipe['files'])<=files
        assert recipe['jobs']==[[f'shm_r8_{base}_fraction_{k}.log',[cmd,'fraction',k]] for k in keys]
    assert not any(f.endswith('.csv') for f in files)
    assert all(Path(f).name==f for f in files)
    raw={f:sha256(Path(f).read_bytes()).hexdigest() for f in sorted(files)}
    doc=dict(rows=rows,changes=sorted(changes),totals=stats,files=raw)
    return doc,data


def replay(rows,data,names):
    import guard_axis_shift as g
    import review_r8_exact as exact
    import review_r8_focus as focus
    import review_r8_verified as easy
    import review_r8_tprofile as profile
    names=names or list(rows)
    assert len(set(names))==len(names) and set(names)<=set(rows)
    g.table()
    for key in names:
        stream=StringIO()
        pars=rows[key]
        with redirect_stdout(stream):
            if key in records.old():g.sector(*pars)
            elif key in easy.plan():easy.run('default',[key])
            elif pars==focus.plan().get(key):profile.run('default',[key])
            else:exact.run('default',[key])
        result=[re.sub(r'mpz\((-?\d+)\)',r'\1',s) for s in stream.getvalue().splitlines()
                if not s.startswith('progress ')]
        assert not any('FAIL' in s for s in result)
        if pars==focus.plan().get(key):
            assert result[-1]==records.lines(f'shm_r8_tprofile_default_{key}.log')[-1]
        block,=records.blocks(result)
        assert block==data[key],key
        print('PASS R8 fresh arithmetic',key,flush=True)
    print('PASS R8 fresh rectangles',len(names),g.F.__name__,flush=True)


def main(mode,path,*keys):
    assert mode in ('freeze','check','replay') and Path(path).name==path
    chdir(Path(__file__).resolve().parent)
    if mode=='freeze':
        assert not keys
        doc,data=bundle(tuple(records.focus()))
        with open(path,'x',encoding='utf-8',newline='\n') as dst:
            json.dump(doc,dst,indent=2)
            dst.write('\n')
    else:
        expected=json.loads(Path(path).read_text(encoding='utf-8'))
        doc,data=bundle(expected['changes'])
        assert doc==expected
        if mode=='check':assert not keys
    print('PASS R8',mode if mode!='replay' else 'preflight',path,'files',len(doc['files']),'no finite CSV')
    if mode=='replay':replay(doc['rows'],data,keys)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main(*sys.argv[1:])
