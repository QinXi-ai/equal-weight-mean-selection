"""Exact recovery. Kept separate from replay."""
from certificate import *
from exact_laws import solution
from collections import Counter
def solve(A,Y,N):
    ans=solution(A,Y)
    if ans is None:return None
    den,x=ans
    return json.dumps((den,list(x.items())),separators=(',',':'))+'\n'
def build_inf(key,N,n,D,factors):
    p=path(key)
    p.parent.mkdir(exist_ok=True)
    tmp=p.with_suffix('.tmp.gz')
    last=0
    with gzip.open(tmp,'wt',encoding='ascii',compresslevel=5) as f:
        for t,(L,r,base,can,j,A,Y,M) in enumerate(infinite(N,n,D,factors)):
            if last!=L:
                print(key,L,t,flush=True)
                last=L
            line=solve(A,Y,M)
            if line is None:raise ArithmeticError((key,L,r,base,can,j,Y))
            f.write(line)
    tmp.replace(p)
    read_inf(key,N,n,D,factors)
def build_cell(key,d,n,b,grid,inner=None,maxdegree=None):
    if maxdegree is None:maxdegree=2*n+5
    data(d,n,b,grid,inner)
    p=path(key)
    p.parent.mkdir(exist_ok=True)
    tmp=p.with_suffix('.tmp.gz')
    resume=None
    if tmp.exists():
        try:
            with gzip.open(tmp,'rt',encoding='ascii')as old:
                rows=old.readlines()
            if rows:
                resume=iter(rows)
                print('will reverify saved prefix',key,len(rows),flush=True)
        except (OSError,EOFError):
            resume=None
        tmp=p.with_suffix('.retry.gz')
    print('cell',key,'d n',d,n,'grid',grid,'inner',inner,flush=True)
    with gzip.open(tmp,'wt',encoding='ascii',compresslevel=5) as f:
        for i,prof in enumerate(one_active(d,grid,inner,omit_zero(n,d)),1):
            line=next(resume,None) if resume else None
            if line:
                from io import StringIO
                exact_pair(*target(prof,(2,),b,n),StringIO(line))
                f.write(line)
                continue
            s=solve(*target(prof,(2,),b,n))
            if s is None:raise ArithmeticError(('one',key,prof))
            f.write(s)
        print(key,'single',i,flush=True)
        stats=Counter()
        for H,small in many_active(d,grid,omit_zero(n,d)):
            line=next(resume,None) if resume else None
            if line:
                from io import StringIO
                deg=json.loads(line)
                assert 2<=deg<=maxdegree
                f.write(line)
                for r in required(H,deg):
                    prof=small+(node(grid[-1]),)*(H-len(r))
                    line=next(resume)
                    exact_pair(*target(prof,r,b,n),StringIO(line))
                    f.write(line)
                stats[deg]+=1
                continue
            for deg in range(2,maxdegree+1):
                buf=[]
                for r in required(H,deg):
                    prof=small+(node(grid[-1]),)*(H-len(r))
                    s=solve(*target(prof,r,b,n))
                    if s is None:break
                    buf.append(s)
                else:
                    f.write(str(deg)+'\n')
                    f.writelines(buf)
                    stats[deg]+=1
                    break
            else:raise ArithmeticError(('multi',key,H,small,r))
    print(key,'multi',stats,flush=True)
    tmp.replace(p)
    return read_cell(key,d,n,b,grid,inner)
