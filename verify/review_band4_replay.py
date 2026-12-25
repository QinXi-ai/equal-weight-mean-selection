"""Reconstruct one exact command from each certificate and check its identity."""
from fractions import Fraction as F
from pathlib import Path
from re import fullmatch
from subprocess import run
from sys import argv,executable
from review_band4_cover import record


def one(lines,prefix):
    rows=[line.removeprefix(prefix) for line in lines if line.startswith(prefix)]
    assert len(rows)==1,(prefix,len(rows))
    return rows[0]


def clean(lines):
    values=[]
    for line in lines:
        if not line or line.startswith(('progress ','cache ','exchange cache ','envelope cache ')):
            continue
        if line.startswith('BEGIN axis '):line=line.split(' precheck seconds ')[0]
        if line.startswith('END axis '):line=line.split(' seconds ')[0]
        values.append(line.replace('mpq(','Fraction(').replace(', ',','))
    return values


def command(path,lines):
    d,n=map(int,one(lines,'target ').split()[:2])
    width,cut,fall=map(F,one(lines,'BEGIN axis ').split()[4:7])
    bins=int(one(lines,'joint subdivision with signed shift ').split()[0])
    sharp=any(l.startswith('PASS finite peak ') for l in lines)
    if sharp:
        delta=F(one(lines,f'PASS quartic {d} {n} delta ').split()[0])
        version='refine'
        if 'Cauchy reciprocal costs' in lines:version='cauchy'
        if 'adaptive displacement intervals' in lines:version='fine'
        if 'pointwise negative exclusion' in lines:version='active'
        if 'integer count restriction' in lines:version='counts'
        prefix=[f'review_band4_{version}.py','axis',str(delta)]
    else:prefix=['review_band4_axis.py']
    m=fullmatch(r'review_band4_(remote|strong|fine|counts)_(\d+)_(\d+)_(\d+)\.log',Path(path).name)
    if m:
        group=m.group(1)
        r,s,id=map(int,m.groups()[1:])
        assert (r,s)==(d,n) and sharp==(group!='remote')
        if sharp:
            assert version==('refine' if group=='strong' else group)
            params=(('.180','.29'),('.1825','.29'),('.1875','.29'),('.190','.29'),
                    ('.185','.25'),('.185','.32'),('.185','.29'))
            assert 1<=id<=14 and delta==F('.0001') and width==F('.003125')
            assert bins==(8 if id<=7 else 12)
            assert (cut,fall)==tuple(map(F,params[(id-1)%7]))
        else:
            assert id in (1,2) and bins==8
            assert width==F('.0125' if id==1 else '.003125')
            assert (cut,fall)==(F('.185'),F('.29'))
    return prefix+list(map(str,(d,n,width,bins,64,65000,cut,fall)))


def check(path,execute):
    pair,meta=record(path)
    src=Path(path).read_text(encoding='utf-8-sig').splitlines()
    args=command(path,src)
    print('command',path,'python -B -u',' '.join(args),flush=True)
    if execute:
        job=run([executable,'-B','-u',*args],capture_output=True,encoding='utf-8',
                cwd=Path(__file__).resolve().parent)
        if job.returncode or job.stderr:
            raise RuntimeError(job.stdout[-1200:]+job.stderr[-1200:])
        before,after=clean(src),clean(job.stdout.splitlines())
        if before!=after:
            for original,new in zip(before,after):
                if original!=new:raise ValueError((path,original,new))
            raise ValueError((path,len(before),len(after)))
        print('PASS deterministic replay',path,'lines',len(before),flush=True)
    return pair


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    mode=argv[1]
    assert mode in ('check','replay') and argv[2:]
    pairs=[check(p,mode=='replay') for p in argv[2:]]
    print('PASS',mode,len(pairs),'unique',len(set(pairs)),sorted(set(pairs)))
