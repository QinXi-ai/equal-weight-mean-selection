"""R7 continuous rectangles, with no dependency on finite-budget tables."""
from fractions import Fraction as F
import json
from pathlib import Path
from sys import argv
from review_r7_cont_plan import trial
from review_r7_cont_series import above
from review_r7_cont_bottom import lower
import review_r7_cont_records as log


def groups():
    first={k:v for k,v in trial().items() if k[-1]=='2' or k in ('c0','d0','c1','d1')}
    second={k:v for k,v in above().items() if k not in ('a4','b4')}
    third={k:v for k,v in lower().items() if k!='cl0'}
    assert (len(first),len(second),len(third))==(8,22,22)
    return first,second,third


def plan():
    rows={}
    for batch,chunk in enumerate(groups(),1):
        script='review_r7_low.py' if batch==3 else 'review_r7_continuous.py'
        for k,v in chunk.items():
            assert k not in rows
            rows[k]=(batch,script,v)
    assert len(rows)==52
    return rows


def rectangles(rows):
    strips=list(map(F,'7 7.125 7.375 7.625 8'.split()))
    knots=list(map(F,'0 .06 .12 .18 .24 .30 .38 .46 .54 .61 .68 .74 .78 .81'.split()))
    expected=[(r,s,x,z) for r,s in zip(strips,strips[1:]) for x,z in zip(knots,knots[1:])]
    regions=[tuple(map(F,v[:4])) for batch,script,v in rows.values()]
    assert sorted(regions)==expected
    area=log.coverage(regions,[(r,s,F('.81')) for r,s in zip(strips,strips[1:])])
    assert area==F(81,5600) and area+F(13,56000)==F(823,56000)
    print('PASS R7 endpoints',len(rows),'rectangles area',area,'plus upper strip',F(13,56000))
    return area


def secondary(rows,partial):
    paths={}
    manifests=[]
    for index in range(1,5):
        name=f'shm_r7_double{index}.json'
        if not Path(name).is_file():continue
        data=json.loads(Path(name).read_text(encoding='utf-8'))
        manifests.append(name)
        for path,(script,mode,key,*spec) in data['jobs']:
            assert key in rows and key not in paths
            assert (script,spec)==rows[key][1:] and mode in ('1','2','3','4','6','8')
            assert path==f'shm_r7_double{index}_{mode}_{key}.log'
            paths[key]=path
    if not partial:assert set(paths)==set(rows)
    return paths,manifests


def audit(partial=False):
    rows=plan()
    area=rectangles(rows)
    secondary_paths,manifests=secondary(rows,partial)
    files=set(manifests)
    jobs={}
    for index in (1,2,3):
        name=f'shm_r7_cont{index}.json'
        files.add(name)
        recipe=json.loads(Path(name).read_text(encoding='utf-8'))
        jobs[index]=recipe['jobs']
    primary={}
    stable={}
    paired=set()
    volume=F(0)
    checks=None
    for key,(index,script,spec) in rows.items():
        first=f'shm_r7_cont{index}_default_{key}.log'
        assert jobs[index].count([first,[script,'default',key,*spec]])==1
        if partial and not Path(first).is_file():continue
        left=log.read(key,spec,first)
        header,core,rec,measure=left
        if checks is None:checks=header
        assert checks==header
        files.add(first)
        second=secondary_paths.get(key)
        if second and Path(second).is_file():
            right=log.read(key,spec,second)
            assert left==right,key
            files.add(second)
            paired.add(key)
        else:assert partial
        primary[key]=rec
        stable[key]=left
        volume+=measure
        print('PASS R7',key,*spec[:4],'water and axis',*rec,'paired',key in paired)
    stats=log.report(list(primary.values()))
    if partial:
        print('Pending GMP',sorted(set(rows)-set(primary)))
        print('Pending Fraction',sorted(set(rows)-paired))
    else:
        assert len(paired)==len(primary)==len(rows) and volume==area
        assert set(stable)==set(rows)
    print('PASS R7 documented coverage',len(primary),'of',len(rows),'axis rectangles',
          'area',volume,'paired',len(paired),'stable lines',21*len(paired),'totals',stats)
    return rows,files,stable,stats


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    assert argv[1:] in ([],['partial'])
    audit(bool(argv[1:]))
