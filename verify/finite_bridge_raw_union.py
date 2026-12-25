"""Recover the complete interval union from raw inputs, without derived band files."""
from collections import Counter,defaultdict
import csv
from fractions import Fraction as F
import json
from pathlib import Path
import sys
from zipfile import ZipFile


def reader(path):
    with open(path,encoding='ascii') as f:
        stream=csv.reader(f)
        next(stream)
        yield from stream


def sources(archive):
    with ZipFile(archive) as zip:
        manifest=json.loads(zip.read('manifest.json'))
    assert manifest['top']==48
    used=set()
    for script,*args in manifest['tasks']:
        name=script.removeprefix('finite_bridge_').removesuffix('.py')
        if not args or args[0]!='check':continue
        if name=='rows':path=args[1]
        elif name in ('switch','extension'):path=args[2]
        elif name in ('geometry','thin'):path=args[1]
        elif name in ('twin','tight_rows','atomic_rows'):path=args[2]
        elif name in ('large','lower','pair_rank_rows'):path=args[3]
        elif name in ('strata_rows','sequence_rows','regression_rows','branch'):
            path=f'finite_bridge_{name.removesuffix("_rows")}_rows_{args[2]}.csv'
        elif name in ('single_rows','slide','pair_rows'):
            path=f'finite_bridge_regression_rows_{args[2]}.csv'
        elif name=='turn_regression':path=f'finite_bridge_turn_rows_{args[2]}.jsonl'
        else:raise AssertionError(name)
        assert path in manifest['files'] and path not in used
        used.add(path)
        yield name,path


def compare(d,h,n,a,b=1):
    """Return the exact sign of X(1/n)-a/b, allowing n=infinity."""
    assert b>0
    D=d-2*h+1
    p,q=(0,1) if n is None else (1,n)
    v=h*(2*q*(d-h)-p*D)*b-2*(h-1)*q*a
    if v<=0:return -1
    diff=v*v-b*b*h*D*(4*q*(d-h)*(q-p*h)+h*D*p*p)
    return (diff>0)-(diff<0)


def adjacent(d,h,a,b,stats):
    assert 2<=h<a and 2*h<=d and (b is None or a<=b)
    assert compare(d,h,b,h)>0 and compare(d,h,a,d)<0
    assert compare(d,h,b,d+1-a)>=0
    assert compare(d,h,b,d*a,2*a-1)>0
    # p=(h+H*(X-h)/(X+h))/2, H=h*(d-1)/(d-2*h+1).
    A=h*(d-1)
    B=(h-2)*(d-2*h+1)
    C=h*(d-2*h+1)
    assert compare(d,h,b,h*(A+B),A-B)>0
    assert compare(d,h,a,h*(A+C),A-C)<0
    stats['ordinary contacts']+=1
    stats['ordinary infinite']+=b is None


def raw(name,path,stats):
    if name=='turn_regression':
        for line in Path(path).read_text(encoding='ascii').splitlines():
            d,n,*rest=json.loads(line)
            assert 2<=n<d and (d+1-n)*(2*n-1)>d*n
            stats['simplex contacts']+=1
            yield d,n,n
        return
    for row in reader(path):
        d=int(row[0])
        if name in ('rows','switch','extension'):
            a,b=int(row[3]),int(row[4]) if row[4] else None
            assert 2<=a and (b is None or a<=b)
            stats['early contacts']+=1
        elif name=='geometry':
            a=b=int(row[1])
            h=int(row[2])
            assert 2<=h<=a and 2*h<=d and compare(d,h,a,d+1-a)>=0
            stats['anchor cells']+=1
        elif name=='branch':
            a=b=int(row[1])
            assert 2<=a<d and (d+1-a)*(2*a-1)>d*a
            stats['simplex contacts']+=1
        elif name=='pair_rank_rows':
            a=b=int(row[1])
            h=int(row[2])
            assert 0<F(row[3])<F(1,2)
            assert all(h<int(v)<=min(a,d) for v in row[4:6])
            adjacent(d,h,a,b,stats)
        else:
            a,b,h=int(row[1]),int(row[2]) if row[2] else None,int(row[3])
            adjacent(d,h,a,b,stats)
            m=int(row[5])
            assert h<m<=min(a,d)
            if name=='thin':
                assert row[4] in ('thin','rotate')
                if row[7]:assert 0<F(row[7])<F(1,2)
            else:
                H=int(row[4])
                assert H in (h,h-1) and H>=3
                if row[6]:assert 0<F(row[6])<F(1,2)
        yield d,a,b


def main(argv):
    if not __debug__:raise RuntimeError('Use assertions')
    queries=defaultdict(dict)
    for d,a,b in reader('remaining_v4.csv'):
        for n in range(int(a),int(b)+1):
            assert n not in queries[int(d)]
            queries[int(d)][n]=[]
    assert sum(map(len,queries.values()))==2596
    events=defaultdict(Counter)
    stats=Counter()
    for name,path in sources('finite_bridge_replay_bundle_2.zip'):
        count=0
        for line,(d,a,b) in enumerate(raw(name,path,stats),1 if path.endswith('.jsonl') else 2):
            assert 29<=d<=1000 and (b is None or b>=a)
            events[d][a]+=1
            if b is not None:events[d][b+1]-=1
            for n,owners in queries.get(d,{}).items():
                if a<=n and (b is None or n<=b):owners.append(f'{path}#{line}')
            count+=1
        assert count
        stats['raw files']+=1
        stats['records']+=count
    # Count covered intervals by a sweep, retaining all active intervals
    # after the last finite event as an infinite tail.
    recovered=[]
    for d,changes in sorted(events.items()):
        level=0
        for n,delta in sorted(changes.items()):
            prev=level
            level+=delta
            assert level>=0
            if not prev and level:start=n
            elif prev and not level:recovered.append((d,start,n-1))
        if level:recovered.append((d,start,None))
    expected=[(int(d),int(a),int(b) if b else None)
              for d,a,b in reader('finite_bridge_complete_48.csv')]
    assert recovered==expected
    assert [d for d,a,b in recovered if b is None]==list(range(29,1001))
    print('PASS raw union',dict(stats),flush=True)
    print('PASS exact dimensions and intervals',len(recovered),'tails',sum(b is None for d,a,b in recovered),
          'bounded cells',sum(b-a+1 for d,a,b in recovered if b is not None))
    records=[(d,n,len(v),' '.join(v)) for d,row in sorted(queries.items()) for n,v in sorted(row.items())]
    for d,n,c,where in records:
        assert bool(c)==any(i==d and a<=n and (b is None or n<=b) for i,a,b in recovered)
    print('PASS direct coverage against v4',sum(c>0 for d,n,c,_ in records),
          'of',len(records),'multiplicity',dict(Counter(r[2] for r in records)))
    if argv:
        assert len(argv)==1
        p=Path(argv[0])
        header=('d','n','num_raw_records','raw_source_and_line')
        if p.exists():
            with p.open(encoding='ascii') as f:
                rows=csv.reader(f)
                assert tuple(next(rows))==header
                assert [(int(d),int(n),int(c),s) for d,n,c,s in rows]==records
            print('PASS existing source index',p)
        else:
            with p.open('x',encoding='ascii',newline='') as f:
                writer=csv.writer(f,lineterminator='\n')
                writer.writerow(header)
                writer.writerows(records)
            print('Source index',p)


if __name__=='__main__':main(sys.argv[1:])
