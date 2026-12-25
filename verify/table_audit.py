"""An independent pointwise check of an existing cover_union snapshot.

Use arbitrary-size bitsets, including infinite tails by sign extension. No
imports from the interval merger or the optimizers. The checks on table
membership complement, and do not replace, the mathematical replays.
"""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
from math import isqrt
from pathlib import Path
import re
import subprocess
import sys


def sha(p):
    h=sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
    return h.hexdigest()


def rows(p):
    s=Path(p).read_text(encoding='utf-8-sig')
    return list(csv.DictReader(io.StringIO(s)))


def intervals(p):
    for entry in rows(p):
        if 'n' in entry:
            d=int(entry['d']);n=int(entry['n'])
            yield d,n,n
        else:
            d=int(entry['d']);l=int(entry['lo'])
            x=entry['hi_empty_means_infinity']
            yield d,l,int(x) if x else None


def span(lo,hi):
    assert lo>0 and (hi is None or hi>=lo)
    return (-1<<(lo-1)) if hi is None else (1<<hi)-(1<<(lo-1))


def limit(n):
    # Strictly less than the threshold iff one of the squared comparisons
    # fails. Start at a point below the contribution p=n-1 and bisect.
    def ok(d):
        return all(d+1>=n+p and (d+1-n-p)**2>=(n-1)*p*(n-p)
                   for p in range(2,n))
    bad=3*n-4
    good=n*n+n
    assert not ok(bad) and ok(good)
    while bad+1<good:
        t=(bad+good)//2
        if ok(t):good=t
        else:bad=t
    return good


def comparison(d,n,p):
    # Compare the manuscript L(d,n,p-1) to (d+1-n)/(dn) by squaring.
    assert 2<=p<=n and 2*p<=d
    a=d-p
    b=d-2*p+1
    x=p*(2*a*n-b)-2*(p-1)*n*(d+1-n)
    r=p*b*(4*a*n*(n-p)+p*b)
    assert x>0
    assert r-x*x==4*n*(p-1)*(n-p)*((d+1-n-p)**2-(n-1)*p*(n-p))
    return r-x*x


def read_log(index):
    log=Path(f'remaining_v{index}.log')
    lines=log.read_text(encoding='utf-8-sig').splitlines()
    assert lines[-1].startswith('onset proof gaps ')
    assert 'assumptions: all d <= 31 all n <= 11 all d >= 729' in lines
    assert 'PASS bridge tail from ceil(7d^(2/3)/5) 513 999 487 rows' in lines
    source={}
    sets={'cells':[],'ranges':[],'receipts':[],'projected':[]}
    for line in lines:
        match=re.fullmatch(r'([\w.-]+\.csv) (\d+) (\d+) ([0-9a-f]{64})',line)
        if match:
            file,count,used,digest=match.groups()
            data=list(intervals(file))
            assert len(data)==int(count) and sum(d<729 for d,_,_ in data)==int(used),file
            kind='ranges' if 'lo' in rows(file)[0] else 'cells'
            sets[kind].append(file)
        else:
            match=re.fullmatch(r'(cells|projected) ([\w.-]+) ([0-9a-f]{64})',line)
            if not match:continue
            role,tag,digest=match.groups()
            kind='receipts' if role=='cells' else 'projected'
            sets[kind].append(tag)
            file=tag if kind=='receipts' else tag+'.json'
        assert file not in source and sha(file)==digest,file
        source[file]=digest
    bridge=sets['ranges'].pop(0)
    assert re.fullmatch(r'finite_bridge_complete_\d+\.csv',bridge)
    assert all(sets.values())
    return log,lines,source,bridge,sets


def certs(sets,source):
    counts=Counter()
    for file in sets['receipts']:
        data=json.loads(Path(file).read_bytes())
        assert data['files'] and data['groups']
        for group,keys in data['groups'].items():
            h=re.fullmatch(r'cell-(\d+)-(\d+)',group)
            assert h and keys and all(k in data['files'] for k in keys)
            d,n=map(int,h.groups())
            yield file,d,n
    seen=set()
    for name in sets['projected']:
        rec=json.loads(Path(name+'.json').read_bytes())
        tab=rows(name+'.csv')
        source[name+'.csv']=sha(name+'.csv')
        assert rec
        batch=int(name.removeprefix('projected_cert'))
        log=f'projected_check{batch}.log'
        lines=Path(log).read_text(encoding='utf-8-sig').splitlines()
        source[log]=sha(log)
        check=[s for s in lines if s.startswith('PASS cell ')]
        assert len(check)==len(rec) and not any('Traceback' in s for s in lines)
        logkeys=[s.split()[1] for s in lines if s.startswith('PASS proj')]
        assert logkeys==[v['key'] for v0 in rec for v in v0['rows']]
        for a,b,line in zip(rec,tab,check,strict=True):
            d,n=a['d'],a['n']
            assert (d,n) not in seen and a['rows']
            seen.add((d,n))
            assert b=={k:str(v) for k,v in a.items() if k!='rows'}
            assert line.startswith(f"PASS cell {d} {n} b {a['b']} ")
            for k in ('profiles','laws','atoms','size'):
                assert a[k]>0 and a[k]==sum(q[k] for q in a['rows'])
                counts[k]+=a[k]
            counts['rows']+=len(a['rows'])
            counts['cells']+=1
            yield name,d,n
    print('PASS projected receipts',dict(counts),flush=True)


def audit(index,full=False):
    log,lines,source,bridge,sets=read_log(index)
    proof=[0]*1000
    weights={}
    def add(name,items):
        before=list(proof)
        for d,l,h in items:
            assert d>0
            if d<1000:proof[d]|=span(l,h)
        # A finite prefix is reported only to compare source contributions.
        weights[name]=sum(((x^y)&((1<<1024)-1)).bit_count()
                          for x,y in zip(proof[1:729],before[1:729]))
    add('baseline',((d,1,None if d<=31 else 11) for d in range(1,729)))
    # Compute the first integer dimension allowed at each budget, separately
    # from cover_union.water. At n>=486 even the linear term exceeds 728.
    water=[]
    for n in range(12,486):
        t=5*n*n+24*n+200
        u=isqrt((t*t-1)//n)+1
        first=1+(15*n+u+9)//10
        assert n*(10*(first-1)-15*n)**2>=t*t
        prev=10*(first-2)-15*n
        assert prev<0 or n*prev**2<t*t
        water.extend((d,n,n) for d in range(first,729))
    add('water',water)
    add(bridge,intervals(bridge))
    # Check bridge tails without relying on the previously loaded prefix.
    tail=[0]*1000
    for d,l,h in intervals(bridge):
        if d<1000:tail[d]|=span(l,h)
    for d in range(513,1000):
        n=1
        while 125*n**3<343*d**2:n+=1
        assert tail[d]>>(n-1)==-1,(d,n)
    for f in sets['cells']+sets['ranges']:add(f,intervals(f))
    groups={}
    for key,d,n in certs(sets,source):groups.setdefault(key,[]).append((d,n,n))
    for key,pieces in groups.items():add(key,pieces)
    advertised=[0]*729
    gapfile=f'remaining_v{index}.csv'
    for d,l,h in intervals(gapfile):
        assert 1<=d<=728 and h is not None and not advertised[d]&span(l,h)
        advertised[d]|=span(l,h)
    missing=[]
    for d in range(1,729):
        assert proof[d]<0 and ~proof[d]==advertised[d],d
        m=~proof[d]
        while m:
            small=m&-m
            missing.append([d,small.bit_length()])
            m-=small
    assert len(missing)==sum(v.bit_count()for v in advertised)
    if missing:
        assert any(f'finite cells {len(missing)} missing tails 0' in ln for ln in lines)
    else:assert 'no gaps' in lines
    # Re-derive the exact eventual regular-simplex threshold from both sides.
    bad=[]
    thresholds={}
    for n in range(4,730):
        t=limit(n)
        assert t>=3*n-3 and t-1>=2*n
        assert (t+1-n)*(2*n-1)>=n*t
        assert min(comparison(t,n,p) for p in range(2,n+1))==0
        assert min(comparison(t-1,n,p) for p in range(2,n+1))<0
        thresholds[n]=t
        if any(j==n and d>=t for d,j in missing):bad.append(n)
        if t>=729:break
    assert thresholds[n]>=729
    assert lines[-1]==f'onset proof gaps {bad} all n >= {max(bad,default=3)+1}'
    args=['--bridge',bridge,'--stop','729','--tailcheck','513','999']
    for kind,files in sets.items():args.extend(['--'+kind,*files])
    if full:
        p=subprocess.run([sys.executable,'-B','cover_union.py',*args],
                         stdout=subprocess.PIPE,check=True,encoding='utf-8')
        def stable(lines):
            return [t for t in lines if not t.startswith('Source changes since replay')]
        assert stable(p.stdout.splitlines())==stable(lines),'receipt or union changed'
        print('PASS full receipt and file digests')
    print('PASS all 728 rows by bitsets, all 487 overlap tails, onset through',n)
    print('Remaining',len(missing),'cells;',len(set(d for d,j in missing)),'dimensions;',missing)
    print('Unsettled thresholds',bad)
    return dict(version=index,sources=source,files={log.name:sha(log),gapfile:sha(gapfile)},
                arguments=args,marginal_counts_d1_728_n1_1024=weights,
                gaps=missing,thresholds=thresholds,threshold_gaps=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser()
    p.add_argument('index',type=int)
    p.add_argument('--full',action='store_true')
    p.add_argument('--save',action='store_true')
    opt=p.parse_args()
    report=audit(opt.index,opt.full)
    name=Path(f'ledger_v{opt.index}.json')
    raw=json.dumps(report,indent=1)+'\n'
    if name.exists():
        assert name.read_text(encoding='utf-8')==raw
        print('PASS frozen ledger',name,sha(name))
    elif opt.save:
        with name.open('x',encoding='utf-8',newline='\n') as f:f.write(raw)
        print('Saved',name,sha(name))
