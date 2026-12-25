"""Replay the eleven R=8 rectangles or verify their join to the finite table."""
from fractions import Fraction as F
from pathlib import Path
import argparse
from csv import reader
from hashlib import sha256
from math import isqrt


def plan():
    bands=[
        ('a','8','8.125','.009',['.71','.73','.745','.757','.767']),
        ('b','8.125','8.375','.0095',['.71','.733','.752','.765']),
        ('c','8.375','8.625','.011',['.71','.74','.761']),
        ('d','8.625','9','.012',['.71','.74','.758'])]
    last=F(8)
    for letter,R,S,w,zs in bands:
        R,S,w=map(F,(R,S,w))
        assert R==last and R<S<=9 and w>0
        last=S
        for l,h in zip(zs,zs[1:]):
            assert F(0)<F(l)<F(h)<=F('.797')
            yield letter,(R,S,F(l),F(h),w,F('.185'),F('.29'))
    assert last==9


def check(filename,expected):
    raw=Path(filename).read_bytes()
    lines=raw.decode('utf-8-sig').splitlines()
    assert not any('FAIL' in s or 'Traceback' in s for s in lines)
    assert lines[-1].startswith('PASS axis')
    out=[]
    for s in lines:
        if s.startswith('PASS sector '):
            a=s.split()
            seg=tuple(map(F,a[2:7]))
            R,S,l,h,w=seg
            assert F(a[10])==2*(1/R-1/S)*(h-l)
            wc,wx=map(int,a[7:9])
            assert 0<=wx<wc
            out.append([seg,wc,wx])
        if s.startswith('BEGIN axis '):
            item=tuple(map(F,s.split()[2:]))
            assert out[-1][0]==item[:5]
            out[-1][0]=item
        if s.startswith('PASS ') and ' boxes ' in s:
            a=s.split()
            assert tuple(map(F,a[1:4]))==(item[0],item[5],item[6])
            leaves,excluded=map(int,(a[5],a[7]))
            assert 0<=excluded<leaves and F(a[-1])>0
            out[-1].extend([leaves,excluded])
        if s.startswith('ratio <= '):
            val=int(s.split()[2])
            assert 0<val<=10**6 and s.endswith(' / 1000000')
            out[-1].append(val)
        if s.startswith('PASS axis '):
            a=s.split()
            assert tuple(map(F,a[2:9]))==out[-1][0]
            assert tuple(map(int,a[9:]))==tuple(out[-1][3:5])
            out[-1].append(True)
    assert all(len(r)==7 for r in out) and [r[0] for r in out]==expected
    print('PASS log',filename,len(out),sha256(raw).hexdigest())
    for r in out:print('sector',*r[0],*r[1:6])
    return out


def contains(item,d,n):
    R,S,l,h=item[:4]
    return R**3<=d<=S**3 and (l*n)**3<=d*d<=(h*n)**3


def audit(outfile=None,suffix='1'):
    records=[]
    for letter in 'abcd':
        records.extend(check('axis8_'+letter+suffix+'.log',[i for a,i in plan() if a==letter]))
    assert len(records)==11
    area=sum((1/R-1/S)*(h-l) for (R,S,l,h,*_),*_ in records)
    print('PASS water/excluded residual/excluded',*[sum(r[i] for r in records) for i in range(1,5)],
          'area',area,'max ratio per million',max(r[5] for r in records))
    # Use only cells which the earlier finite table has left to us.
    src=Path('remaining_v4.csv')
    with src.open(encoding='utf8',newline='') as f:items=list(reader(f))
    assert items[0]==['d','lo','hi_empty_means_infinity']
    count=0
    rows=[]
    for d,l,h in items[1:]:
        d,l,h=map(int,(d,l,h))
        if d<512:continue
        assert d<729 and l<=h
        for n in range(l,h+1):
            assert any(contains(r[0],d,n) for r in records),(d,n)
            count+=1
        rows.append((d,l,h))
    assert count==1287 and {d for d,l,h in rows}==set(range(512,729))
    print('PASS joins',len(rows),'segments',count,'cells of',src,sha256(src.read_bytes()).hexdigest())
    for stop,n,p in [(512,85,47),(343,63,35)]:
        assert (n-1)*p*(n-p)>(stop-n-p)**2
        assert 2*(stop+1)-3*(n-1)>0
        assert (2*(stop+1)-3*(n-1))**2>(n-1)**3
        onset=max(n+i+isqrt((n-1)*i*(n-i)-1) for i in range(2,n))
        assert onset>=stop
        print('PASS onset arithmetic',stop,n,p,onset)
    if outfile is not None:
        with Path(outfile).open('x',encoding='ascii',newline='') as f:
            f.write(','.join(items[0])+'\n')
            for row in rows:f.write(','.join(map(str,row))+'\n')


def replay(bands):
    import guard_axis_shift as g
    print('exact engine',g.F.__module__,flush=True)
    g.table()
    for letter,vals in plan():
        if letter in bands:g.sector(*map(str,vals))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    p=argparse.ArgumentParser()
    p.add_argument('--run',choices=['a','b','c','d','abcd'])
    p.add_argument('--out')
    p.add_argument('--suffix',default='1')
    a=p.parse_args()
    if a.run:replay(a.run)
    else:audit(a.out,a.suffix)
