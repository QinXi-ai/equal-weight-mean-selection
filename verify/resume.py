"""Recover even interrupted gzip prefixes. Always fully replay the final proof."""
import gzip, time, json, sys
from collections import Counter
import rows, preceding
from certificate import path,one_active,many_active,omit_zero,required,node,target,data,read_cell
from generate import solve
def old_lines(key):
    p=path(key)
    # Geometry changed after discovery stopped. The old prefix is preserved.
    stale={'n11_d4.jsonl.part1798063830220940600.gz',
           'nest22_d24_level0.jsonl.part1798077008242418200.gz'}
    options=[q for q in p.parent.glob(key+'.jsonl.*.gz') if q.name not in stale]
    if not options:return
    prev=max(options,key=lambda x:x.stat().st_size)
    print('reusing complete lines from',prev.name,flush=True)
    n=0
    try:
        with gzip.open(prev,'rb') as f:
            for raw in f:
                if not raw.endswith(b'\n'):break
                yield raw.rstrip(b'\r\n').decode('ascii')+'\n'
                n+=1
    except EOFError:pass
    print('recovered',n,'lines, final proof will be replayed',flush=True)

def write(key,gen,verify):
    p=path(key)
    if not p.exists():
        tmp=p.with_suffix(f'.part{time.time_ns()}.gz')
        resume=old_lines(key)
        saved=next(resume,None)
        from itertools import chain
        seq=chain([saved],resume) if saved else iter(())
        with gzip.open(tmp,'wt',encoding='ascii',compresslevel=4,newline='\n') as f:
            for count,line in enumerate(gen(seq),1):
                f.write(line)
                if count%25000==0:print(key,'line',count,flush=True)
        assert not next(seq,None)
        assert not p.exists()
        tmp.rename(p)
    return verify()
def row(d,n):
    args=rows.settings(d,n)
    rows.check_parameters(*args)
    key,d,j,n,stop,bs,g,inner=args
    pts=rows.poly(d,j,bs)
    def generate(seq):
        it=rows.profiles(d,g,inner)
        if len(inner)==4:
            from two_centers import profiles_two
            it=profiles_two(d,g,inner)
        for prof in it:
            mat=None
            for b,k in pts:
                x=next(seq,None)
                if not x:
                    if mat is None:mat,s,z=rows.forms(prof,n)
                    x=solve(mat,rows.rhs(s,z,b,k),len(mat[0]))
                    if x is None:raise ValueError((key,prof,b,k))
                yield x
    return write(key,generate,lambda:rows.replay(*args))

def cell(n,d):
    return exact_cell(preceding.cell(n,d))

def exact_cell(args):
    key,d,n,b,g,inner=args
    data(d,n,b,g,inner)
    def generate(seq):
        for prof in one_active(d,g,inner,omit_zero(n,d)):
            line=next(seq,None)
            if not line:
                line=solve(*target(prof,(2,),b,n))
                if not line:raise ValueError(('one',key,prof))
            yield line
        print('finished single',key,flush=True)
        stats=Counter()
        for H,small in many_active(d,g,omit_zero(n,d)):
            line=next(seq,None)
            if line:
                deg=json.loads(line)
                assert type(deg)==int and 2<=deg<=512
                lines=[next(seq,None)for r in required(H,deg)]
                if all(lines):
                    yield line
                    yield from lines
                    stats[deg]+=1
                    continue
            for deg in range(2,2*n+7):
                buf=[]
                for r in required(H,deg):
                    prof=small+(node(g[-1]),)*(H-len(r))
                    v=solve(*target(prof,r,b,n))
                    if not v:break
                    buf.append(v)
                else:
                    yield str(deg)+'\n'
                    yield from buf
                    stats[deg]+=1
                    break
            else:raise ValueError(('multi',key,H,small,r))
        print('finished multi',key,stats,flush=True)
    return write(key,generate,lambda:read_cell(*args))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    f={'row':row,'cell':cell}[sys.argv[1]]
    for arg in sys.argv[2:]:
        a,b=map(int,arg.split('/'))
        print('begin',sys.argv[1],a,b,flush=True)
        f(a,b)
