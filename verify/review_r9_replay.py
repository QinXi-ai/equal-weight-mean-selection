"""Recompute the 17 new R9 rectangles or the entire 27-rectangle R9 cover."""
import os
import sys
from fractions import Fraction as Q
from json import dump
from pathlib import Path


def plan():
    rows={}
    for tag,r,s,c,w,ends,widths in (
        ('a','9','9.4','.175','.018',['.5','.55','.60','.64','.67'],['.016','.016','.015','.013']),
        ('b','9.4','10','.17','.020',['.5','.56','.62','.67'],['.018','.018','.016'])):
        edges=['0','.1','.2','.3','.4']+ends
        for j,(l,h,wd) in enumerate(zip(edges[:-1],edges[1:],[w]*5+widths,strict=True)):
            rows[tag+str(j)]=[r,s,l,h,wd,c,'.29','4000' if j<5 else '5000']
    assert len(rows)==17
    return rows


def recipe(path):
    files=['anchor_rational.py','guard_contrast.py','guard_joint_shift.py',
           'guard_spread_water.py','guard_two_contrasts.py','review_local_mass.py',
           'review_sign_verify.py','review_signs_128_v1.jsonl','review_r9_replay.py',
           'review_r9_lower.py']
    jobs=[[f'shm_r9_fraction_{key}.log',['review_r9_replay.py','fraction',key]]
          for key in plan()]
    assert all(Path(f).is_file() for f in files)
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':len(jobs)},dst,indent=1)
        dst.write('\n')


def run(engine,names):
    assert engine in ('fraction','default')
    if engine=='fraction':os.environ['COLT_FRACTION']='1'
    import review_r9_lower as a
    g=a.g
    if engine=='fraction':assert g.F is Q
    rows=plan()
    if names==['full']:
        from replay_joint import plan as upper
        rows.update({f'u{j}':[*map(str,row),'.29','50000'] for j,row in enumerate(upper())})
        names=[]
    names=names or list(rows)
    assert set(names)<=set(rows) and len(names)==len(set(names))
    print('R9 engine',g.F.__name__,'jobs',names,flush=True)
    g.table()
    area=Q(0)
    for key in names:
        r,s,l,h,w,c,f,limit=rows[key]
        rule=a.sector if Q(l)<Q('.5') else g.sector
        rule(r,s,l,h,w,c,f,limit=int(limit))
        area+=(1/Q(r)-1/Q(s))*(Q(h)-Q(l))
    if set(names)==set(rows):
        assert area==(Q(1,9)-Q(1,10))*Q('.772' if len(rows)==27 else '.67')
    print('PASS R9 requested',names,'area',area,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    os.chdir(Path(__file__).resolve().parent)
    if sys.argv[1]=='recipe':recipe(sys.argv[2])
    else:run(sys.argv[1],sys.argv[2:])
