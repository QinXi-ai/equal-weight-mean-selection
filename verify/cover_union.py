"""Union of proved budget intervals, with an exact list of the uncovered cells.

The inputs have separate replay commands. This script checks the union of
their domains. It does not promote a generated certificate to a proof.
"""
from collections import Counter,defaultdict
import argparse
import csv
import json
import re
from hashlib import sha256
from math import isqrt
from pathlib import Path


def water(d,n):
    # d+1 >= n^(3/2)/2+3n/2+(12/5)*sqrt(n)+2+20/sqrt(n).
    l=10*(d-1)-15*n
    return n>=10 and l>=0 and n*l*l>=(5*n*n+24*n+200)**2


def onset(n):
    # ceil(n-1+p+sqrt((n-1)*p*(n-p))).
    assert n>=4
    return max(n+p+isqrt((n-1)*p*(n-p)-1) for p in range(2,n))


def combine(items):
    out=[]
    for l,h in sorted(items,key=lambda c:(c[0],c[1] or 0)):
        assert l>0 and (h is None or h>=l)
        if out and out[-1][1] is None:break
        if not out or out[-1][1]+1<l:
            out.append([l,h])
        elif h is None or h>out[-1][1]:
            out[-1][1]=h
    return out


def holes(items):
    start=1
    for l,h in combine(items):
        if start<l:yield start,l-1
        if h is None:return
        start=h+1
    yield start,None


def main(a):
    assert __debug__
    assert 32<=a.stop<=3375 and 31<=a.rows<a.stop and 11<=a.cols
    proved=defaultdict(list)
    for d in range(1,a.stop):
        if d<=a.rows:
            proved[d].append((1,None))
            continue
        k=a.cols
        while water(d,k+1):k+=1
        proved[d].append((1,k))
    extra=Counter()
    bridge=defaultdict(list)
    for file in [a.bridge]+a.cells+a.ranges:
        p=Path(file)
        raw=p.read_bytes()
        with p.open(encoding='utf-8-sig',newline='') as f:
            rows=list(csv.DictReader(f))
        assert rows
        for r in rows:
            d=int(r['d'])
            if 'lo' in r:
                lo=int(r['lo'])
                x=r['hi_empty_means_infinity']
                hi=int(x) if x else None
            else:
                lo=hi=int(r['n'])
            assert d>0 and lo>=1 and (hi is None or hi>=lo)
            if file==a.bridge:
                bridge[d].append((lo,hi))
            if d<a.stop:
                proved[d].append((lo,hi))
                extra[file]+=1
        print(p,len(rows),extra[file],sha256(raw).hexdigest())
    for first,last in a.tailcheck:
        assert 1<=first<=last
        for d in range(first,last+1):
            lo,hi=combine(bridge[d])[-1]
            # lo <= ceil((7/5)d^(2/3)), checked without radicals.
            assert hi is None and 125*(lo-1)**3<343*d*d,(d,lo,hi)
        print('PASS bridge tail from ceil(7d^(2/3)/5)',first,last,last-first+1,'rows')
    if a.receipts:
        from audit_manifests import audit
        seen={}
        for file in a.receipts:
            p=Path(file)
            raw=p.read_bytes()
            audit(p,seen)
            assert raw==p.read_bytes()
            for name in json.loads(raw)['groups']:
                m=re.fullmatch(r'cell-([1-9][0-9]*)-([1-9][0-9]*)',name)
                assert m,name
                d,n=map(int,m.groups())
                if d<a.stop:proved[d].append((n,n))
            print('cells',p,sha256(raw).hexdigest())
        print('PASS unique files in cell receipts',len(seen))
    if a.projected:
        from audit_projected import inventory
        for prefix in a.projected:
            for d,n in sorted(inventory(prefix)):
                if d<a.stop:proved[d].append((n,n))
            print('projected',prefix,sha256(Path(prefix+'.json').read_bytes()).hexdigest())
    result=[]
    for d in range(1,a.stop):
        gap=list(holes(proved[d]))
        test=combine(proved[d]+gap)
        assert test==[[1,None]]
        if not gap:continue
        for lo,hi in gap:
            result.append((d,lo,hi))
    print('assumptions: all d <=',a.rows,'all n <=',a.cols,'all d >=',a.stop)
    if result:
        print('gaps',len(result),'rows',len({r[0] for r in result}),
              'finite cells',sum(h-l+1 for d,l,h in result if h),
              'missing tails',sum(h is None for d,l,h in result))
        print('first open dimension',result[0][0],'last',result[-1][0])
    else: print('no gaps')
    by_d=defaultdict(list)
    for d,l,h in result:by_d[d].append((l,h))
    for d in a.report:
        if 0<d<a.stop:print('row',d,by_d[d])
    for l,h in zip([32,35,40,50,100,150,200,300,400,513,729,1000,1728],
                   [34,39,49,99,149,199,299,399,512,728,999,1727,3374]):
        s=[(i,j) for d,i,j in result if l<=d<=h]
        if not s:continue
        print('band',l,h,'rows',sum(bool(by_d[d]) for d in range(l,h+1)),
              'segments',len(s),'unbounded',sum(j is None for i,j in s),
              'finite',sum(j-i+1 for i,j in s if j is not None))
    bad=[]
    # After a first n with onset(n)>=stop, monotonicity settles the rest.
    n=4
    while onset(n)<a.stop:
        t=onset(n)
        if any(d>=t and l<=n and (h is None or h>=n) for d,l,h in result):
            bad.append(n)
        n+=1
    print('onset proof gaps',bad,'all n >=',max(bad,default=3)+1)
    if a.out:
        with Path(a.out).open('x',encoding='utf-8',newline='') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(['d','lo','hi_empty_means_infinity'])
            w.writerows(result)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--bridge',required=True)
    p.add_argument('--tailcheck',action='append',nargs=2,type=int,default=[])
    p.add_argument('--receipts',nargs='*',default=[])
    p.add_argument('--projected',nargs='*',default=[])
    p.add_argument('--cells',nargs='*',default=['universal_geom_'+s+'.csv' for s in
                   ['cells1','cells2','center_cells1','frontier1']])
    p.add_argument('--ranges',nargs='*',default=[])
    p.add_argument('--stop',type=int,required=True)
    p.add_argument('--rows',type=int,default=31)
    p.add_argument('--cols',type=int,default=11)
    p.add_argument('--out')
    p.add_argument('--report',nargs='*',type=int,default=[32,33,34,35,36,37,38,39,
                   40,45,50,60,64,75,100,125,150,200,300,400,480,512,513,729,999])
    if not __debug__:raise RuntimeError('Do not use -O')
    main(p.parse_args())
