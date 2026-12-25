"""Produce a disjoint, unbounded proof index for the selection constant.

This locates a certificate. Arithmetic verification of that certificate
is a separate task. All endpoints are inclusive and an empty end is infinity.
CSV and JSONL locations are physical 1-based lines. JSON pointers are keys.
"""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import io
import json
import os
from pathlib import Path
from zipfile import ZipFile

from envelope_exact import onset, solve, radical_text, decimal, enclosure
from finite_bridge_raw_union import raw, sources

ROOT=Path(__file__).resolve().parent
FILE=ROOT/'table_index_v21.csv'
FIELDS='d_first d_last n_first n_last method source location guide'.split()
BUNDLE='finite_bridge_replay_bundle_2.zip'
RANGES=['axis8_cover1.csv','review_band7_cover5.csv','review_band6_cover5.csv',
        'review_band4_cover2.csv','review_band5_joint4.csv']
STAGES=['water','bridge','R8','R7','R6','R4','R5','geometry','frontier','projection']
GUIDE={
    'unit':'universal_base3_proof_ZH.md','base':'universal_base3_proof_ZH.md',
    'column':'universal_baseline_proof_ZH.md','row':'universal_baseline_proof_ZH.md',
    'low':'LOW_ROWS_ZH.md','water':'WATER_ONSET_ZH.md','bridge':'FINITE_BRIDGE_ZH.md',
    'R8':'AXIS_SHIFT_ZH.md','R7':'REVIEW_BAND7_ZH.md','R6':'REVIEW_BAND6_ZH.md',
    'R4':'REVIEW_CENTERED_ZH.md','R5':'REVIEW_CENTERED_ZH.md',
    'geometry':'universal_geom_proof_guide_ZH.md','frontier':'universal_baseline_proof_ZH.md',
    'projection':'PROJECTED_ZH.md','R9':'REVIEW_R9_ZH.md','R10':'AFFINE_SHIFT_ZH.md',
    'R12':'ANCHOR_SHIFT_ZH.md','R15':'SIGNED_SHIFT_ZH.md','R18':'SECTOR_COST_ZH.md',
    'R20':'RANGE_COST_ZH.md','R30':'RESIDUAL_LAYERS_ZH.md'}
HIGH=[9,10,12,15,18,20,30]


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def read(name):
    return json.loads(Path(name).read_bytes())


def water(d,n):
    u=10*(d-1)-15*n
    return n>=10 and u>=0 and n*u*u>=(5*n*n+24*n+200)**2


def rectangles():
    plan=read('baseline_plan1.json')['groups']
    assert len(plan)==42 and len({key for grp in plan.values() for key in grp})==1029
    yield 1,None,1,1,'unit',GUIDE['unit'],'n=1'
    yield 1,None,2,3,'base','universal_base3_verify.py','n=2,3'
    for n in range(4,12):
        key='column-'+str(n)
        assert plan[key]
        yield 1,None,n,n,'column','baseline_plan1.json','groups/'+key
    yield 1,5,12,None,'low',GUIDE['low'],'1-3'
    yield 6,7,12,None,'low','low_rows_exact.py','check'
    for d in range(8,32):
        key='row-'+str(d)
        assert plan[key]
        yield d,d,12,None,'row','baseline_plan1.json','groups/'+key
    for i,r in enumerate(HIGH):
        high=HIGH[i+1]**3-1 if i+1<len(HIGH) else None
        key='R'+str(r)
        yield r**3,high,12,None,key,GUIDE[key],'all budgets'


def source_rows():
    ledger=read('ledger_v21.json')
    assert ledger['version']==21 and not ledger['gaps'] and not ledger['threshold_gaps']
    for p,h in {**ledger['sources'],**ledger['files']}.items():assert sha(p)==h,p
    args=ledger['arguments']
    def paths(start,stop=None):
        return args[args.index('--'+start)+1:args.index('--'+stop) if stop else None]
    assert paths('ranges','receipts')==RANGES
    cells=paths('cells','ranges')
    assert len(cells)==len(set(cells))==27
    assert paths('projected')==['projected_cert'+str(i) for i in range(1,22)]
    # Water test is evaluated on its whole possible integer domain. For larger
    # n the linear factor is negative and remains so.
    for d in range(32,729):
        for n in range(12,10*(d-1)//15+1):
            if water(d,n):yield d,n,n,'water',GUIDE['water'],'criterion'
    # Attribute a bridge to individual raw rows, never to a merged interval.
    with ZipFile(BUNDLE) as z:
        manifest=json.loads(z.read('manifest.json'))
    stats=Counter()
    seen=set()
    for name,p in sources(BUNDLE):
        assert sha(p)==manifest['files'][p] and p not in seen
        seen.add(p)
        for i,(d,a,b) in enumerate(raw(name,p,stats),1 if p.endswith('.jsonl') else 2):
            stats['records']+=1
            yield d,a,b,'bridge',p,str(i)
    assert len(seen)==104 and stats['records']==175850
    for p,role in zip(RANGES+cells,STAGES[2:7]+['geometry']*len(cells),strict=True):
        with open(p,encoding='utf-8-sig',newline='') as f:
            reader=csv.DictReader(f)
            for v in reader:
                d=int(v['d'])
                if 'n' in v:a=b=int(v['n'])
                else:
                    a=int(v['lo'])
                    h=v['hi_empty_means_infinity']
                    b=int(h) if h else None
                yield d,a,b,role,p,str(reader.line_num)
    for p in paths('receipts','projected'):
        for key,group in read(p)['groups'].items():
            label,d,n=key.split('-')
            assert label=='cell' and group==read('baseline_plan1.json')['groups'][key]
            yield int(d),int(n),int(n),'frontier',p,'groups/'+key
    for tag in paths('projected'):
        p=tag+'.csv'
        with open(p,encoding='utf-8-sig',newline='') as f:
            rows=csv.DictReader(f)
            for v,j in zip(rows,read(tag+'.json'),strict=True):
                assert v=={k:str(t) for k,t in j.items() if k!='rows'} and j['rows']
                yield j['d'],j['n'],j['n'],'projection',p,str(rows.line_num)


def build():
    # Entries are inserted in stage order. Among raw rows of the same type
    # prefer a ray, then a longer finite interval. Events happen at lo, hi+1.
    events=defaultdict(lambda:defaultdict(list))
    for i,(d,a,b,stage,p,k) in enumerate(source_rows()):
        assert a>=1 and (b is None or a<=b)
        if d<32 or d>=729 or b is not None and b<12:continue
        key=(STAGES.index(stage),b is not None,a-b if b else 0,i,stage,p,k)
        events[d][max(12,a)].append((True,key))
        if b is not None:events[d][b+1].append((False,key))
    assert set(events)==set(range(32,729))
    parts=list(rectangles())
    for d,changes in sorted(events.items()):
        assert min(changes)==12
        active=set()
        spans=[]
        endpoints=sorted(changes)
        for a,nxt in zip(endpoints,[*endpoints[1:],None],strict=True):
            for plus,key in changes[a]:
                if plus:active.add(key)
                else:active.remove(key)
            assert active,('gap',d,a)
            method,p,loc=min(active)[-3:]
            b=None if nxt is None else nxt-1
            assert b is not None or min(active)[1] is False
            # The water theorem applies separately at all included n.
            if spans and spans[-1][4:]==(method,p,loc):
                assert spans[-1][3]+1==a
                spans[-1]=(d,d,spans[-1][2],b,method,p,loc)
            else:spans.append((d,d,a,b,method,p,loc))
        parts.extend(spans)
    report=sorted([(*x,GUIDE[x[4]]) for x in parts],key=lambda t:(t[0],t[2]))
    check(report)
    return report


def check(rows):
    # Sweep the other direction over dimension breakpoints. At every point,
    # the budget intervals must be consecutive, with exactly one infinite ray.
    events=defaultdict(list)
    files=set()
    for i,(a,b,n,m,role,p,k,g) in enumerate(rows):
        assert 1<=a and 1<=n and (b is None or a<=b) and (m is None or n<=m)
        assert role in GUIDE and GUIDE[role]==g and k
        files.update((p,g))
        events[a].append((True,i))
        if b is not None:events[b+1].append((False,i))
    assert all(Path(p).is_file() and Path(p).stat().st_size>0 for p in files)
    active=set()
    assert min(events)==1
    for d,updates in sorted(events.items()):
        for add,i in updates:
            if add:active.add(i)
            else:active.remove(i)
        next_n=1
        for i in sorted(active,key=lambda i:rows[i][2]):
            n,m=rows[i][2:4]
            assert n==next_n,(d,next_n,rows[i])
            next_n=m+1 if m is not None else None
        assert next_n is None,d
    assert all(rows[i][1] is None for i in active)
    print('PASS positive integer quadrant, disjoint rectangles',len(rows),
          'distinct dimension intervals',len(events),'nonempty source files',len(files))
    gains=Counter()
    for a,b,n,m,role,*_ in rows:
        if role not in STAGES[2:]:continue
        assert b==a and m is not None
        gains[role]+=m-n+1
    counts=[gains[v] for v in STAGES[2:]]
    assert counts==[31,59,109,7,22,1343,8,56],counts
    left=sum(counts)
    print('After water and raw bridge',left)
    for role in STAGES[2:]:
        left-=gains[role]
        print(role,'additional',gains[role],'remaining',left)
    assert left==0


def freeze(save):
    result=build()
    s=io.StringIO(newline='')
    w=csv.writer(s,lineterminator='\n')
    w.writerow(FIELDS)
    w.writerows(result)
    data=s.getvalue().encode('utf-8')
    if save and not FILE.exists():
        with FILE.open('xb') as f:f.write(data)
    assert FILE.read_bytes()==data
    print('PASS proof index',FILE.name,sha(FILE))


def locate(d,n):
    if type(d)!=int or type(n)!=int or min(d,n)<1:raise ValueError('positive integers required')
    with FILE.open(encoding='utf-8',newline='') as f:
        reader=csv.DictReader(f)
        assert reader.fieldnames==FIELDS
        matches=[]
        for x in reader:
            if (int(x['d_first'])<=d and (not x['d_last'] or int(x['d_last'])>=d) and
                int(x['n_first'])<=n and (not x['n_last'] or int(x['n_last'])>=n)):
                matches.append((reader.line_num,x))
    assert len(matches)==1
    return matches[0]


def query(d,n):
    i,x=locate(d,n)
    ans=solve(d,n)
    print('d',d,'n',n,'C=E',radical_text(ans.value),'p',*ans.winners)
    if n>1:print('T_n',onset(n)[0])
    else:print('T_n 1')
    print('enclosure',*[decimal(t,16) for t in enclosure(ans.value,16)])
    print(FILE.name,'line',i,x['method'],x['source'],x['location'],'guide',x['guide'])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    os.chdir(ROOT)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--save',action='store_true')
    parser.add_argument('pairs',nargs='*',type=int)
    opt=parser.parse_args()
    if not opt.pairs or opt.save:freeze(opt.save)
    if len(opt.pairs)%2:parser.error('give d n in pairs')
    for d,n in zip(opt.pairs[::2],opt.pairs[1::2],strict=True):query(d,n)
