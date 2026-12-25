"""Direct R9 cover, independent of every finite-budget CSV.

Check frozen inputs, compare all interval outputs across rational backends,
and verify the absence of gaps using exact endpoints in each strip.
"""
import ast
import json
import re
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from os import chdir
from pathlib import Path
from subprocess import run
from review_r9_replay import plan
from review_local_mass import ceil,floor,spec


def lines(path):
    rows=Path(path).read_text(encoding='utf-8-sig').splitlines()
    assert rows and not any(s in x for x in rows for s in ('FAIL','Traceback','Error')),path
    return [re.sub(r'mpz\((-?\d+)\)',r'\1',x) for x in rows]


def blocks(src):
    i=0
    while i<len(src):
        if not src[i].startswith(('BEGIN lower ','BEGIN wide ','PASS sector ')):
            i+=1
            continue
        block=src[i:i+20]
        assert len(block)==20 and block[-1].startswith('PASS ')
        yield block
        i+=20


def signed_header(src):
    assert src[1].startswith('PASS ') and src[1].endswith('review_signs_128_v1.jsonl sizes 128 atoms 4151 largest n 128')
    assert src[2].startswith('bounds 1:1,2:2,3:3,')
    assert src[3:6]==['max (h - 0 )_+^2/n = 5','max (h - 1 )_+^2/n = 36/11',
                     'max (h - 2 )_+^2/n = 25/11']
    return src[2:6]


def r9rows():
    from replay_joint import plan as top
    rows=plan()
    rows.update({f'u{i}':[*map(str,t),'.29','50000'] for i,t in enumerate(top())})
    return rows


def parse(block,pars,label):
    assert len(block)==20
    R,S,x,z,w,c,f=map(F,pars[:7])
    j=1 if label in ('lower','wide') else 0
    info=block[j].split()
    assert info[:2]==['PASS','sector'] and len(info)==11
    assert tuple(map(F,info[2:7]))==(R,S,x,z,w)
    n,exc,depth=map(int,info[7:10])
    assert 0<=exc<n and 0<=depth<=54
    area=(1/R-1/S)*(z-x)
    assert area>0 and F(info[10])==2*area
    p=ast.literal_eval(block[j+1])
    assert all(type(v) is int for v in p.values())
    assert p['x']==x*10**6 and p['z']==z*10**6
    start=block[0 if j else 2].split()
    last=block[-1].split()
    assert start[:2]==['BEGIN',label] and last[:2]==['PASS',label]
    assert tuple(map(F,start[2:9]))==(R,S,x,z,w,c,f)==tuple(map(F,last[2:9]))
    assert start[9:]==([str(pars[7])] if j else [])
    sub=block[3].split()
    assert sub[0]=='PASS' and tuple(map(F,sub[1:4]))==(R,c,f)
    assert sub[4::2]==['boxes','excluded','depth','volume']
    total,skip,d=map(int,sub[5:10:2])
    assert 0<=skip<total and 0<=d<=54 and tuple(map(int,last[9:]))==(total,skip)
    vol=F(sub[-1])
    assert vol>0
    metrics={}
    for name,line in zip('M act eps anchor small W Lam R X energy kdy dz ratio ik iS'.split(),
                         block[4:-1],strict=True):
        k,op,value,sep,scale=line.split()
        assert (k,op,sep,scale)==(name,'<=','/','1000000')
        metrics[name]=int(value)
    assert 0<metrics['ratio']<=10**6 and metrics['anchor']<=10**6
    assert 0<=metrics['act']<=10**6 and 0<metrics['energy']<=10**6
    return p,(n,exc,total,skip,metrics['ratio']),area,vol


def base_volume(p,R,z):
    # The profile table saves outward millionths, whereas the actual checker
    # uses all rational digits. Reconstruct a two-sided enclosure for B_max.
    def endpoint(round_up):
        b,ell=(F(p[k]+(not round_up),10**6) for k in ('b','ell'))
        J=floor((1-(z/(2*R**2*b-z))**2)/4)
        V=ceil((F(3,2)-ell)**2/((1+2*ell)*J))
        return V-F(1,4)+F(p['defect'],10**6)/R**2
    return endpoint(False),endpoint(True)


def coverage(regions,expected):
    total=F(0)
    for r,s,top in expected:
        prev=F(0)
        for x,z in sorted((x,z) for R,S,x,z in regions if (R,S)==(r,s)):
            assert x==prev and z>x,(r,s,prev,x,z)
            prev=z
            total+=(1/r-1/s)*(z-x)
        assert prev==top
    assert {(r,s) for r,s,x,z in regions}=={(r,s) for r,s,z in expected}
    return total


def local():
    import review_peel
    import review_local_mass as m
    import review_local_small10 as s
    def forbidden(*args,**kwargs):
        raise RuntimeError('No greedy prefixes in this proof')
    old=review_peel.prefix
    out=StringIO()
    try:
        review_peel.prefix=forbidden
        with redirect_stdout(out):
            m.verify(9)
            s.verify(9)
    finally:
        review_peel.prefix=old
    result=out.getvalue().splitlines()
    assert result[:2]==lines('shm_high1_12_review_local_mass.log')[2:4]
    assert result[2:]==lines('review_local_small10_2.log')[2:4]
    print('PASS R9 water prerequisites and no-prefix small variance, leaves 839 and 1390')


def validate():
    rows=r9rows()
    assert len(rows)==27
    src=lines('review_r9_full1.log')
    assert src[0]==f'R9 engine mpq jobs {list(rows)}'
    ref=signed_header(src)
    a,b=map(lines,['joint9_fraction1.log','joint9_full1.log'])
    assert a[0]=='exact engine fractions' and b[0]=='exact engine gmpy2'
    assert signed_header(a)==signed_header(b)==ref
    assert a[6:]==b[6:] and a[-1]=='PASS joint nine 8444 1258 area 17/15000'
    upper=list(blocks(a))
    assert len(a)==len(b)==207 and len(upper)==10
    regions=[]
    count=[]
    area=F(0)
    for (key,pars),block in zip(rows.items(),blocks(src),strict=True):
        R,S,x,z,w,c,f=map(F,pars[:7])
        label='lower' if x<F('.5') else 'joint'
        p,record,v,vol=parse(block,pars,label)
        assert p['scale']==9*10**6 and p['defect']==600000 and p['e']==870000
        assert (R,S,c) in [(9,F('9.4'),F('.175')),(F('9.4'),10,F('.17'))] and f==F('.29')
        assert p['tau']<=240000 and p['H']>=350000 and p['T']>=460000 and p['U']>=530000
        assert p['etaR']<=1900000 and p['kap']>=626000 and p['b']>=819000
        assert p['C']>=220000 and p['Gmin']>=0 and p['floorG']>=-p['g']
        if not x:assert p['floorG']>=0
        h,l=base_volume(p,R,z)
        assert h*F('.87')<=vol<=l*F('.87')
        if key.startswith('u'):
            assert upper[int(key[1:])]==block
        else:
            other=lines(f'shm_r9_fraction_{key}.log')
            assert other[0]==f'R9 engine Fraction jobs {[key]}' and signed_header(other)==ref
            assert other[6:-1]==block and other[-1]==f'PASS R9 requested {[key]} area {v}'
        area+=v
        regions.append((R,S,x,z))
        count.append(record)
        print('PASS R9',key,'region',R,S,x,z,'water and residual',*record)
    assert len(src)==547 and src[-1]==f'PASS R9 requested {list(rows)} area {area}'
    c=spec(9)['z']
    assert coverage(regions,[(F(9),F('9.4'),c),(F('9.4'),F(10),c)])==area==F(193,22500)
    stats=[sum(t) for t in list(zip(*count))[:4]]+[max(t[-1] for t in count)]
    assert stats==[36803,3457,19667,2597,999990]
    print('PASS R9 double replay',len(rows),'rectangles',20*len(rows),'stable lines',
          'area',area,'totals',stats)
    return rows


def bundle():
    local()
    rows=validate()
    recipe=json.loads(Path('shm_r9_fraction1.json').read_text(encoding='utf-8'))
    assert recipe['jobs']==[[f'shm_r9_fraction_{key}.log',
           ['review_r9_replay.py','fraction',key]] for key in plan()]
    files={*recipe['files'],*(r[0] for r in recipe['jobs']),Path(__file__).name,
           'shm_r9_fraction1.json','review_r9_full1.log','replay_joint.py','joint9_full1.log',
           'joint9_fraction1.log','shm_high1_12_review_local_mass.log','review_local_small10_2.log',
           'review_local_small10.py','review_peel.py'}
    assert not any(x.endswith('.csv') for x in files)
    digests={x:sha256(Path(x).read_bytes()).hexdigest() for x in sorted(files)}
    return dict(rows=rows,files=digests)


def main(mode,path):
    assert mode in ('freeze','check','replay') and Path(path).name==path
    chdir(Path(__file__).resolve().parent)
    data=bundle()
    if mode=='freeze':
        with open(path,'x',encoding='utf-8',newline='\n') as dst:
            json.dump(data,dst,indent=2)
            dst.write('\n')
    else:
        assert data==json.loads(Path(path).read_text(encoding='utf-8'))
    print('PASS R9',mode if mode!='replay' else 'preflight',path,'files',len(data['files']),'no finite CSV')
    if mode=='replay':
        proc=run([sys.executable,'-B','-u','review_r9_replay.py','default','full'],
                 capture_output=True,encoding='utf-8')
        if proc.returncode or proc.stderr:raise RuntimeError(proc.stdout[-1200:]+proc.stderr[-1200:])
        got=[re.sub(r'mpz\((-?\d+)\)',r'\1',s) for s in proc.stdout.splitlines()]
        assert len(got)==547 and got[2:]==lines('review_r9_full1.log')[2:]
        print('PASS R9 fresh arithmetic 27 rectangles')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main(*sys.argv[1:])
