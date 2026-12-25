"""Compare R7 arithmetic records and independently bracket exact box volumes."""
import ast
from fractions import Fraction as F
from pathlib import Path
import re
from sys import argv
from review_local_mass import ceil,floor,up
from review_r9_check import coverage,lines,signed_header


def volume_bounds(p,R,x,z):
    """Use the recorded millionths for both endpoints of every variable."""
    scale=10**6
    low={'T','U','ell','b'}
    def interval(k):
        positive=int(k in low)
        return F(p[k]-1+positive,scale),F(p[k]+positive,scale)
    b,B=interval('b')
    el,eh=interval('ell')
    dl,dh=interval('defect')
    yl,yh=interval('e')
    u,U=interval('U')
    t,T=interval('T')
    tl,th=interval('Tup')
    sl,sh=interval('S')
    L,H=interval('etaR')
    def base(b,e,d):
        J=floor((1-(z/(2*R**2*b-z))**2)/4)
        V=ceil((F(3,2)-e)**2/((1+2*e)*J))
        return V-F(1,4)+min(F('.76'),d)/R**2
    lowB,highB=base(B,eh,dl),base(b,el,dh)
    a,h=L*up(tl/U),H*up(th/u)
    cl=max(1-th*z,min(1-T*x,a*a/4))
    ch=max(1-tl*z,min(1-t*x,h*h/4))
    assert 0<cl<=ch<=1
    al,ah=ceil(a*up(cl)-ch),ceil(h*up(ch)-cl)
    if x:
        al=min(al,(up(1+L*L/(U*x))-1)/2)
        ah=min(ah,(up(1+H*H/(u*x))-1)/2)
    lowY=min(yl,F('.91'),ceil((1+al)*sl/2))
    highY=min(yh,F('.91'),ceil((1+ah)*sh/2))
    assert 0<lowB<=highB and 0<lowY<=highY<1
    return lowB*lowY,highB*highY


def parse(key,spec,src,kind):
    R,S,x,z,width,c,f=map(F,spec)
    assert 7<=R<S<=8 and 0<=x<z<=F('.81') and width>0
    assert c>=F('.17') and 0<=f<1
    for y in (F(0),F('.91')):
        assert c*c*(1-f*y)>=F('.17')**2*(1-y/4)
    area=(1/R-1/S)*(z-x)
    progress=[int(s.split()[1]) for s in src if s.startswith('progress ')]
    raw=[s for s in src if not s.startswith('progress ')]
    assert len(raw)==28
    params=' '.join(map(str,(R,S,x,z,width,c,f)))
    assert raw[0]==f'BEGIN R7 continuous {key} {kind} {params}'
    assert raw[-1].rsplit(' ',1)[0]==f'PASS R7 continuous {key} {kind} {params} area {area} seconds'
    assert raw[1].startswith('PASS preliminary 7-8 ')
    prelim=re.sub(r'(?:mpq|Fraction)\((-?\d+), *(\d+)\)',r'\1/\2',raw[1])
    assert prelim=="PASS preliminary 7-8 {'onset': 997433909/1000000000, 'eta': 2198887249/10000000000, 'E': 15774554383/10000000000, 'theta': 2236450489/10000000000, 'split': 9708145869/10000000000, 'J': 1249851971/5000000000}"
    header=signed_header(raw[1:])
    water=raw[7].split()
    assert water[:2]==['PASS','profile'] and tuple(map(F,water[2:7]))==(R,S,x,z,width)
    assert water[7::2]==['leaves','excluded','depth','volume']
    count,skip,depth=map(int,water[8:13:2])
    assert 0<=skip<count and 0<=depth<=57 and F(water[-1])==2*area
    assert raw[8].startswith('outward millionths ')
    p=ast.literal_eval(raw[8].removeprefix('outward millionths '))
    assert all(type(v) is int for v in p.values())
    assert p['scale']==7*10**6 and p['x']==x*10**6 and p['z']==z*10**6
    assert p['T']>=400000 and p['H']>=295000 and p['U']>=360000 and p['kap']>=540000
    assert p['tau']<=295000 and p['b']>=778000 and p['C']>=140000 and p['g']<=230000
    assert p['floorG']>=-p['g'] and p['Gmin']>=0 and 0<p['tcap']<333333
    if not x:assert p['floorG']>=0
    assert raw[9].startswith(f'BEGIN axis {key} precheck seconds ')
    axis=raw[10].split()
    assert axis[0]=='PASS' and tuple(map(F,axis[1:4]))==(R,c,f)
    assert axis[4::2]==['boxes','excluded','depth','volume']
    leaves,exclude,d=map(int,axis[5:10:2])
    assert 0<=exclude<leaves<=45000 and 0<=d<=54
    assert progress==list(range(10000,leaves+1,10000))
    a,b=volume_bounds(p,R,x,z)
    assert a<=F(axis[-1])<=b,(key,a,F(axis[-1]),b)
    metrics={}
    for line,name in zip(raw[11:26],'M act eps anchor small W Lam R X energy kdy dz ratio ik iS'.split(),strict=True):
        k,op,n,sep,scale=line.split()
        assert (k,op,sep,scale)==(name,'<=','/','1000000')
        metrics[k]=int(n)
    assert all(0<=metrics[k]<=10**6 for k in ('act','anchor','energy','eps','ratio'))
    assert 0<metrics['ratio'] and max(metrics['X'],metrics['R'])<=500000
    parts=raw[26].split()
    assert parts[:3]==['t','splits',key]
    success,rescued,failed=map(int,parts[3:])
    assert 0<=rescued<=leaves and success>=2*rescued and failed>=0
    core=[raw[0].replace(' '+kind+' ',' '),*raw[7:9],*raw[10:27],raw[-1].replace(
        ' '+kind+' ',' ').rsplit(' seconds ',1)[0]]
    assert len(core)==21
    record=(count,skip,leaves,exclude,metrics['ratio'],success,rescued,failed)
    return header,core,record,area


def read(key,spec,path):
    return parse(key,spec,lines(path),'mpq' if '_default_' in str(path) else 'Fraction')


def report(record):
    values=[sum(t) for t in zip(*record,strict=True)]
    values[4]=max(r[4] for r in record)
    return values


def probe(files):
    import json
    records=[]
    for name in files:
        jobs=json.loads(Path(name).read_text(encoding='utf-8'))['jobs']
        for log,(_,mode,key,*spec) in jobs:
            if not Path(log).is_file():continue
            if 'PASS R7 continuous' not in Path(log).read_text(encoding='utf-8'):continue
            _,_,rec,area=read(key,spec,log)
            print('PASS R7',key,*rec,area)
            records.append(rec)
    print('PASS R7 available',len(records),report(records))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    probe(argv[1:])
