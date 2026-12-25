"""Frozen inputs and deterministic subprocess replay for the two upper finite bands."""
import ast
import json
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from os import chdir
from pathlib import Path
from sys import argv
from review_band4_bridge import cells,intervals,leaf,lines,one,replay
from review_band6_cover import record


BASE='remaining_v4.csv'
TABLE={6:'finite_bridge_complete_23.csv',7:'finite_bridge_complete_16.csv'}
CHECK={i:f'review_band{i}_cover5.csv' for i in TABLE}
SMALL={6:'review_band6_smallF2.log',7:'review_band7_small1.log'}
ROWS={
    6:[('partition5','6.75 7 .7702 .7898 .005',10500,31),
       ('partition6','6.5 6.75 .7777 .7999 .005',11500,38),
       ('edge7','6.25 6.5 .7793 .8056 .007',12500,45),
       ('edge9','6.125 6.25 .7837 .8103 .005',11000,23),
       ('joint1','6 6.125 .7894 .8148 .007',45000,14)],
    7:[('polyfast4','7 7.125 .756 .765 .007',8000,4),
       ('many12','7 7.125 .765 .776 .004',6500,18),
       ('many13','7 7.125 .776 .787 .004',6500,18),
       ('many11','7.125 7.25 .7603 .7844 .0033',8000,43),
       ('many9','7.25 7.5 .7578 .781 .0065',6000,80),
       ('polyfast7','7.5 7.75 .754 .777 .0065',5000,88),
       ('polyfast8','7.75 8 .751 .772 .0065',5000,87)]}
COUNTS={6:(151,120,67963,24859),7:(338,169,40872,11940)}


def small(band):
    path=SMALL[band]
    src=lines(path)
    one(src,f'PASS preliminary {band}-{band+1} ')
    profile=one(src,'PASS profile ').split()
    R,S,x,z,width=map(F,profile[:5])
    n,exc,d,vol=leaf(profile[5:],57,'volume')
    assert vol==2*(1/R-1/S)*(z-x)
    p=ast.literal_eval(one(src[:3],'outward millionths '))
    assert p['scale']==band*10**6
    if band==6:
        assert tuple((R,S,x,z,width))==(6,7,F('.764'),F('.819'),F('.016'))
        assert p['defect']<=479000 and p['T']==537500
        info=one(src,'PASS small ').split()
        assert tuple(map(F,info[:7]))==(R,S,x,z,F('.16'),F('.185'),F('.29'))
        assert info[7]=='e' and 0<F(info[8])<=F('.503')
        assert info[-4:]==['goal','129/200','H','2']
        s,skip,deep,total=leaf(info[9:-4],54,'volume')
        q=ast.literal_eval(one(src[3:],'outward millionths '))
        assert q['T0']>=2000000 and 0<q['M/T']<10**6 and 0<q['W/D']<645000
        args=['review_band6_small.py','6','7','.764','.819','.016','.16']
    else:
        assert tuple((R,S,x,z,width))==(7,8,0,F('.823'),F('.08'))
        assert p['T']==400000 and p['C']>=217000 and p['H']>=370000
        assert p['b']>=778000 and p['U']>=487000 and p['tau']<=273000
        assert p['defect']<=760000 and p['e']<=910000
        prefix='PASS 7 <= r <= 8, cut >= 17/100 boxes '
        s,skip,deep,total=leaf(['leaves']+one(src,prefix).split(),54,'volume')
        line=one(src,'per 1e6: lower T0 ').split()
        assert int(line[0])>=2500000 and line[1:3]==['upper','M/T'] and int(line[3])<10**6
        assert line[4:8]==['upper','W/D','if',"V'<1/4"]
        assert line[9:]==['goal','8987/12950','k','43/200'] and F(int(line[8]),10**6)<F(line[10])
        assert one(src,'PASS small-variance hypothesis for actual cut ')=='7/40 rate 29/100'
        args=['review_band7_small.py']
    assert total==(1/R-1/S)*(z-x)*(2-F(p['T'],10**6))*F('10.5')
    print('PASS small',band,'profile',n,'small',s,'volume',total)
    return path,args


def volume(band,src,r,x,z,value):
    # Old 3-D logs contain the rational volume but round profile endpoints
    # to 1e-6. Recompute an enclosure. Replay asserts the exact identity.
    p=ast.literal_eval(one(src[:next(i for i,t in enumerate(src) if t.startswith('BEGIN axis '))],
                           'outward millionths '))
    scale=10**10
    def floor(x):return F((x*scale)//1,scale)
    def ceil(x):return -floor(-x)
    def root(x):return F(1+isqrt((x*scale**2)//1),scale)
    fee,loss=(F('.503'),F('.479')) if band==6 else (F('.91'),F('.76'))
    def end(s):
        lower=lambda k:F(p[k]+(1-s),10**6)
        upper=lambda k:F(p[k]-(1-s),10**6)
        b,ell,U=map(lower,('b','ell','U'))
        J=floor((1-(z/(2*r*r*b-z))**2)/4)
        V=ceil((F(3,2)-ell)**2/((1+2*ell)*J))
        au=(root(1+upper('etaR')**2/(U*x))-1)/2
        e=min(upper('e'),fee,ceil((1+au)*upper('S')/2))
        return (V-F(1,4)+min(upper('defect'),loss)/r**2)*e
    assert 0<end(0)<=value<=end(1)<=F('10.5'),(band,r,value,end(0),end(1))


def axis(band,kind,region,limit):
    path=f'review_band{band}_axis_{kind}.log'
    src=lines(path)
    pars=region.split()+['.185','.29']
    r,s,x,z,width,cut,fall=map(F,pars)
    (R,S,X,Z),meta=record(path,band)
    assert (r,s,x,z)==(R,S,X,Z) and meta[3]<=limit
    begin=one(src,'BEGIN axis ').split()
    assert tuple(map(F,begin[:7]))==tuple(map(F,pars))
    assert begin[7]==('polyfast' if band==7 else 'polymean')
    tail=pars+['54',str(limit)]
    if kind.startswith('many'):
        assert band==7 and one(src,'tilt method many parameters ').split()==tail
        args=['review_band7_mix.py',*tail,'many']
    elif kind.startswith('polyfast'):
        assert band==7 and not any(t.startswith('tilt method ') for t in src)
        args=['review_band7_filter.py',*pars,'polyfast','54',str(limit)]
    elif kind=='joint1':
        assert band==6 and one(src,'joint subdivision with signed shift ')=='10 R6'
        assert 'sign restricted amplitude and positive edge energy' in src
        args=['review_band5_sign.py','6','10',*pars,'64',str(limit),'mean']
    else:
        name='edge' if kind.startswith('edge') else 'partition'
        assert band==6 and kind.startswith(name)
        assert one(src,'half-grid radius and chi partition ')=='4'
        assert ('centred edge and finite k' in src)==(name=='edge')
        args=[f'review_band6_{name}.py','4',*tail,'mean']
    if kind!='joint1':volume(band,src,r,x,z,meta[6])
    return path,args,(r,s,x,z),meta


def coverage(band,jobs):
    size,segments,nprofile,naxis=COUNTS[band]
    pool=cells(BASE,band**3,(band+1)**3)
    for d,l,h in intervals(TABLE[band]):
        if band**3<=d<(band+1)**3:
            pool-={(j,n) for j,n in pool if j==d and l<=n and (h is None or n<=h)}
    if band==7:
        pool={(d,n) for d,n in pool if d*d*10**9<=(823*n)**3}
    else:
        assert all((764*n)**3<=d*d*10**9<=(819*n)**3 for d,n in pool)
    assert len(pool)==size and sum(1 for _ in intervals(CHECK[band]))==segments
    assert pool==cells(CHECK[band],0,512)
    jobs[f'R{band}-small']=list(small(band))
    seen=set()
    N=M=0
    for row in ROWS[band]:
        path,args,(r,s,x,z),meta=axis(band,*row[:3])
        key=f'R{band}-{row[0]}'
        assert key not in jobs
        jobs[key]=[path,args]
        here={(d,n) for d,n in pool if r**3<=d<=s**3 and (n*x)**3<=d*d<=(n*z)**3}
        assert len(here)==row[3] and seen.isdisjoint(here)
        seen.update(here)
        N+=meta[0]
        M+=meta[3]
        print('PASS rectangle',key,'profile',meta[0],'axis',meta[3],'cells',len(here),'ratio',meta[-1])
    assert seen==pool and N==nprofile and M==naxis,(band,len(seen),len(pool),N,M)
    print('PASS band',band,'original',size,'covered',len(seen),'overlap',0,'residual',0,
          'profile leaves',N,'axis leaves',M)
    return seen


def sources(jobs):
    files={BASE,*TABLE.values(),*CHECK.values(),'review_signs_128_v1.jsonl'}
    todo=[Path(__file__).name]
    for path,cmd in jobs.values():
        files.add(path)
        todo.append(cmd[0])
    while todo:
        name=todo.pop()
        if name in files:continue
        path=Path(name)
        assert path.is_file() and path.name==name
        files.add(name)
        for node in ast.walk(ast.parse(path.read_text(encoding='utf-8-sig'))):
            modules=[]
            if isinstance(node,ast.ImportFrom) and node.module:modules.append(node.module)
            if isinstance(node,ast.Import):modules.extend(m.name for m in node.names)
            todo.extend(m+'.py' for m in modules if Path(m+'.py').is_file())
    return {p:sha256(Path(p).read_bytes()).hexdigest() for p in sorted(files)}


def bundle():
    jobs={}
    low=coverage(6,jobs)
    high=coverage(7,jobs)
    assert len(jobs)==14 and low.isdisjoint(high)
    return dict(jobs=jobs,cells=[list(p) for p in sorted(low|high)],files=sources(jobs))


def main(mode,manifest,*args):
    chdir(Path(__file__).resolve().parent)
    assert mode in ('freeze','check','replay')
    data=bundle()
    if mode=='freeze':
        assert not args
        with open(manifest,'x',encoding='utf-8',newline='\n') as f:
            json.dump(data,f,indent=2)
            f.write('\n')
    else:
        frozen=json.loads(Path(manifest).read_text(encoding='utf-8'))
        if data!=frozen:
            drift=[p for p in set(data['files'])|set(frozen['files'])
                   if data['files'].get(p)!=frozen['files'].get(p)]
            raise ValueError(('Manifest mismatch',sorted(drift)))
        if mode=='check':assert not args
    print('PASS',mode if mode!='replay' else 'preflight',manifest,
          'files',len(data['files']),'jobs',len(data['jobs']),flush=True)
    if mode=='replay':
        names=list(args or data['jobs'])
        assert len(set(names))==len(names) and all(k in data['jobs'] for k in names)
        for key in names:replay(key,data['jobs'][key])
        print('PASS full requested replay',len(names),names)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main(*argv[1:])
