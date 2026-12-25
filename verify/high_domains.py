"""Integer and rational joins for the high-dimensional certificate chain.

Uses the frozen outputs of high_repeat.py and review_r9_check.py. This
script checks their projections and endpoints, not the interval engines.
"""
import ast
from collections import Counter
import csv
from fractions import Fraction as F
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

from review_local_mass import spec
import guard_range_cost as costs
import guard_local_mass as floor30

ROOT=Path(__file__).resolve().parent
R=(8,9,10,12,15,18,20,25,30)
BOUNDS=dict(zip(R,map(F,'.797 .772 .751 .728 .706 .692 .685 .673 .666'.split()),strict=True))


def sha(p):
    return sha256(Path(p).read_bytes()).hexdigest()


def inputs():
    lock=json.loads(Path('high_fraction1.json').read_bytes())
    for f,h in lock['sources'].items():assert sha(f)==h,f
    result=[]
    for r in lock['jobs']:
        assert sha(r['output'])==r['reference']
        result.append(Path(r['output']).read_text(encoding='utf-8-sig').splitlines())
    return result


def water(out):
    assert len(out)==2*len(R)
    for i,r in enumerate(R):
        z=BOUNDS[r]
        p=spec(r)
        assert z==p['z']
        n=r*r/z
        a=10*(r**3-1)-15*n
        # For fixed z divide the original water bound by r^3.
        # All positive corrections decrease when r increases.
        assert a>0 and n*a*a>(5*n*n+24*n+200)**2
        line=out[2*i].split()
        assert line[:3]==['PASS','r','>='] and int(line[3])==r and int(line[5])==r**3
        assert F(line[-1])==2*z/r and 0<=int(line[9])<int(line[7])
        val=ast.literal_eval(out[2*i+1].split('1e6 ')[1])
        assert 3*val['tau']<10**6 and p['tau']<F(1,3)
        for k in 'T C U H b kap'.split():
            assert val[k]>=p[k]*10**6
        for k in 'g pair tau sig defect e Vmax'.split():
            assert val[k]<=p[k]*10**6
    print('PASS water joins',len(R),'rays, old sufficient bound and z caps',*BOUNDS.values())


def sector(lines):
    indices=[i for i,v in enumerate(lines) if v.startswith('PASS sector ')]
    out=[]
    for i,j in zip(indices,[*indices[1:],len(lines)],strict=True):
        sub=lines[i:j]
        head=sub[0].split()
        a,b,x,y,w=map(F,head[2:7])
        m,n,depth=map(int,head[7:10])
        assert 0<a<b and 0<=x<y and 0<w and 0<=n<m and depth<=54
        assert 2*(1/a-1/b)*(y-x)==F(head[10])
        p=ast.literal_eval(sub[1])
        assert p['z']==y*10**6 and p.get('x',x*10**6)==x*10**6
        assert p.get('tcap',p['tau'])*3<10**6
        rec,=[s.split() for s in sub if s.startswith('PASS ') and ' boxes ' in s and 'volume' in s]
        assert F(rec[1])==a and rec[4]=='boxes' and F(rec[-1])>0
        c,f=map(F,rec[2:4])
        q,h=map(int,rec[5:8:2])
        assert 0<=h<q
        ratio,=[int(s.split()[2]) for s in sub if s.startswith('ratio <= ')]
        assert 0<ratio<=10**6
        # Ratio is rounded upward. Actual strictness is checked at each leaf.
        out.append(((a,b,x,y,w,c,f),(m,n,q,h,ratio)))
    return out


def chain(rows,start,stop,top):
    # Sweep in r, retaining closed edges and checking no uncovered z.
    knots=sorted({v for row in rows for v in row[:2]})
    assert knots[0]==start and knots[-1]==stop
    for a,b in zip(knots,knots[1:]):
        end=F(0)
        for x,y in sorted((x,y) for r,s,x,y,*_ in rows if r<=a and b<=s):
            assert x==end and y>x,(a,b,x,y,end)
            end=y
        assert end==top,(a,b,end,top)
    assert sum((1/a-1/b)*(y-x) for a,b,x,y,*_ in rows)==(F(1,start)-F(1,stop))*top


def audit_sectors(all_lines):
    for idx,r,s,k,wm,cm in [(31,10,12,10,61607,9883),(0,12,15,6,13280,11456),
                            (1,15,18,5,4688,39128),(2,18,20,5,2152,4250)]:
        entries=sector(all_lines[idx])
        assert len(entries)==k
        chain([v for v,c in entries],r,s,BOUNDS[r])
        assert sum(c[0] for v,c in entries)==wm and sum(c[2] for v,c in entries)==cm
        for v,c in entries:
            cut,fall=v[-2:]
            # The mass comparison required by the small variance subcase.
            assert 0<=fall<=F('.29')
            assert cut**2*(1-fall*spec(r)['e'])>=F('.12')**2
        print('PASS',r,s,k,'closed rectangles, water and residual leaves',wm,cm,
              'max upward ratio per million',max(c[-1] for v,c in entries))
    r9=json.loads(Path('review_r9_check1.json').read_bytes())
    for p,h in r9['files'].items():assert sha(p)==h,p
    direct=[tuple(map(F,q[:7])) for q in r9['rows'].values()]
    assert len(direct)==27
    chain(direct,9,10,BOUNDS[9])
    assert {v for v,c in sector(all_lines[32])}=={v for v in direct if v[2]>=F('.67')}
    for a,b,x,y,w,c,f in direct:
        for v in (F(0),F('.87')):
            assert c*c*(1-f*v)>=F('.13')**2*(1-v/4)
    print('PASS 9 10 closed rectangles',len(direct),'including the 10 double-checked upper sectors')
    rings=[t for i in range(27,31) for t,c in sector(all_lines[i])]
    assert len(rings)==11
    for a,b,x,y,w,c,f in rings:
        for v in (F(0),F('.91')):assert c*c*(1-f*v)>=F('.15')**2*(1-v/4)
    count=0
    with open('axis8_cover1.csv',encoding='ascii',newline='') as f:
        for row in csv.DictReader(f):
            d,l,h=map(int,row.values())
            assert 512<=d<729 and 0<l<=h
            for n in range(l,h+1):
                assert any(a**3<=d<=b**3 and (x*n)**3<=d*d<=(y*n)**3
                           for a,b,x,y,*_ in rings),(d,n)
                count+=1
    assert count==1287
    print('PASS 8 9 exact cubing,',count,'cells in eleven rectangles')


def last_rays(data):
    out=data[3]
    for r,s in ((20,25),(25,30)):
        line,=[t.split() for t in out if t.startswith('PASS '+str(r)+' ')]
        assert list(map(F,line[2:4]))==[F('.13'),F('.25')]
        costs.parameters(r,F('.13'),F('.25'),s)
        assert F(line[-1])==(costs.Vmax-F(1,4)+costs.defect)*costs.e
        assert costs.beta==BOUNDS[r]/r**2 and costs.tmin==spec(r)['T']/s
        assert costs.tau<F(1,3)
        print('PASS',r,s,'residual leaves',line[5],'volume',line[-1])
    assert data[4][:2]==data[6]
    assert floor30.r==30 and floor30.beta*30**2==F(2,3)>=BOUNDS[30]
    assert F(data[4][1].split()[-1])==F(2,3)/30
    assert F(data[4][2].split()[-1])==(floor30.Vmax-F(1,4)+floor30.defect)*floor30.e
    assert floor30.tau<F(1,3)
    for j in (3,4):
        ratios=[F(s.split()[2]) for s in data[j] if s.startswith('ratio <= ')]
        assert len(ratios)==5-j and all(0<v<10**6 for v in ratios)
    print('PASS r>=30 to infinity, water and residual leaves',data[4][1].split()[5],
          data[4][2].split()[3],'z up to 2/3')
    assert data[5][1]=='PASS shifted rounding rational boxes 768 covered 0 96/125'
    assert data[5][-1].startswith('normalized <= 886273 / 1000000')
    print('PASS extra r>=60 check')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    os.chdir(ROOT)
    data=inputs()
    water(data[12])
    audit_sectors(data)
    last_rays(data)
    print('PASS high-dimensional joins for all d>=729 and axis8_cover1.csv')
