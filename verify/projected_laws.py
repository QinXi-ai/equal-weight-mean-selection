"""Compressed moment certificates for finitely many low labels.

Only the builder imports the numerical optimizer. The replay checks the
original rows including any rows eliminated during discovery.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import lcm
import gzip
import json

from certificate import data, path
from preceding import check_branch
from sparse_replay import fields, choices, atom, entries, clear
from universal import hull, node, partitions
from slots import legal
import fast_low


def exact(values):
    q=lcm(*(u.denominator for u in values))
    return [u.numerator*(q//u.denominator) for u in values]


def coefficients(n,b,H,D,points,counts,fixed=False):
    """The last fixed groups are reserved singleton labels."""
    assert H>=1 and n>=2 and D>=0 and len(points)==len(counts)
    assert all(isinstance(w,F) for v in points for w in v)
    fixed=int(fixed)
    assert 0<=fixed<=len(counts)
    if fixed:assert H==1 and counts[-fixed:]==(1,)*fixed
    r=sum(counts)-int(fixed)
    L=D-int(fixed)
    assert min(2,L)<=r<=L
    a=F(L,r) if r else F(1)
    c=F(L*(L-1),r*(r-1)) if r>1 else F(1)
    free=len(counts)-fixed
    one=lambda i:F(1) if i>=free else a
    def two(i,k):
        if i<free and k<free:return c
        if i>=free and k>=free:return F(1)
        return a
    alpha=1+b/n
    kap=2*b-alpha
    theta=(1-b)/(1-b/n)
    eta=1-b
    u=[(t,kap*f) for t,f in points]
    groups=range(len(counts))
    def linear(l):
        return sum(one(i)*counts[i]*u[i][l] for i in groups)
    def edge(i,k):
        return (two(i,k)*counts[i]*(counts[k]-(i==k))*
                (u[i][0]*u[k][1]+u[i][1]*u[k][0])/2)
    y=[F(1)]
    y.extend(one(i)*counts[i]*(alpha*u[i][0]+u[i][1])/2 for i in groups)
    y.extend(edge(i,k) for i,k in fields(counts,())[0])
    if H>1:
        X=n-H*theta
        Y=n-b-H*eta
        z0,z1=linear(0),linear(1)
        q=(X*Y-X*z1-Y*z0+sum(edge(i,k) for i in groups for k in groups)
           -(kap*z0-z1)/2)
        y.append(theta)
        y.extend(one(i)*counts[i]*(eta*u[i][0]+theta*u[i][1])/2 for i in groups)
        if H>=3:y.append(theta*eta)
        y.append(q)
    return y


def bernstein(n,b,H,c,y,parts):
    """Convert a symmetric compressed coefficient to a full Bernstein row.

    A zero-weight high label is binary. The last high group is retained
    in the replay even when its moments can be inferred by summing rows.
    """
    k=len(c)
    assert 1<=len(parts)<=H and min(parts)>0 and sum(parts)>=2
    cuts=fields(c,())[0]
    P=y[1:k+1]
    pairs=dict(zip(cuts,y[1+k:]))
    def U(i,j):
        return pairs.get((min(i,j),max(i,j)),F(0))
    a=1+k+len(cuts)
    th=y[a]
    eta=1-b
    C=th*eta
    qa=y[a+1:a+1+k]
    qb=[(n-1)*p-H*v-sum(U(i,j) for j in range(k)) for i,(p,v) in enumerate(zip(P,qa))]
    Q=y[-1]
    L=(n-1)*th-sum(qa)-(H-1)*C
    E=n-sum(P)-H*th
    S=(n-1)*E-sum(qb)-(H-2)*L-Q
    D=sum(parts)
    non=Counter(parts)
    reps=list(non)
    zero=H-len(parts)
    if zero:
        reps.insert(0,0)
        non[0]=zero
    high=tuple(non[r] for r in reps if r)
    low=c+((zero,) if zero else ())
    z=low+high
    I,ext=fields(low,high)
    u=[F(r,D) for r in reps]
    def sig(i,j,diag):
        return F(reps[i]*(reps[j]-diag),D*(D-1))
    diag=[S*w+Q*sig(i,i,1) for i,w in enumerate(u)]
    pi=P+[z[k+i]*(th+E*v) for i,v in enumerate(u)]
    if min(diag)<0 or min(pi)<0:return None
    assert sum(pi)==n
    rhs=[F(1)]+pi
    for i,j in I:
        if j<k:v=U(i,j)
        elif i<k:v=z[j]*(qa[i]+u[j-k]*qb[i])
        else:
            f=C+L*(u[i-k]+u[j-k])+Q*sig(i-k,j-k,0)
            if z[j]>(i==j) and f<0:return None
            v=z[i]*((z[j]-(i==j))*f+(i==j)*diag[i-k])
        if v<0:return None
        rhs.append(v)
    rhs.extend(z[i]*diag[i-k] for i in ext)
    return low,high,exact(rhs)


def parts_for(H,D):
    for h in range(1,min(D,H)+1):
        yield from partitions(D,h)


def check_bern(n,args,rec):
    low,high,y=args
    den,pairs=rec
    assert type(den)==int and den>0 and pairs
    size=choices(low+(n,)*len(high),n)[-1]
    total=size+len(fields(low,high)[1])
    z=[0]*len(y)
    count=0
    for i,w in pairs:
        assert type(i)==type(w)==int and 0<=i<total and w>0
        for j,v in entries(low,high,n,i):
            z[j]+=w*v
        count+=i<size
    assert all(a*y[0]==den*b for a,b in zip(z,y,strict=True))
    return count


def check_slots(n,H,k,y,rec):
    den,*items=rec
    assert type(den)==int and den>0 and items
    scale=lcm(*(u for v in items for u in v[-6:-1:2]))
    assert scale>0
    acc=[0]*len(y)
    for item in items:
        assert len(item)==len(k)+7 and all(type(u)==int for u in item)
        r=item[:-7]
        w=item[-1]
        assert w>0 and all(0<=u<=v for u,v in zip(r,k)) and sum(r)<=n
        aa,cc,qq=legal(H,n-sum(r),*item[-7:-1])
        au=int(aa*scale)
        v=[1]+r+[r[i]*(r[j]-(i==j)) for i,j in fields(k,())[0]]
        stop=len(v)
        v.extend([au]+[au*u for u in r])
        if H>=3:v.append(int(cc*scale))
        v.append(int(qq*scale))
        assert len(v)==len(y)
        for j,x in enumerate(v):acc[j]+=w*x
    assert all(a*b.denominator==b.numerator*den*(1 if j<stop else scale)
               for j,(a,b) in enumerate(zip(acc,y,strict=True)))
    return len(items)


def group(prof,mark=None):
    q=Counter(prof)
    p=tuple(sorted(q,key=lambda t:-q[t]))
    c=tuple(q[t] for t in p)
    for fixed in marked_points(mark):
        p+=(fixed,)
        c+=(1,)
    return p,c


def one(n,b,H,D,prof,mark=None):
    p,c=group(prof,mark)
    y=coefficients(n,b,H,D,p,c,len(marked_points(mark)))
    return c,y


def replay_line(n,b,H,c,y,line):
    if H==1:
        return 'binary',1,fast_low.check(c,n,exact(y),line)
    rec=json.loads(line)
    if isinstance(rec[0],int) and rec[0]<0:
        D=-rec[0]
        assert 2<=D<=256
        hits=0
        for parts,sol in zip(parts_for(H,D),rec[1:],strict=True):
            args=bernstein(n,b,H,c,y,parts)
            assert args
            hits+=check_bern(n,args,sol)
        return 'degree'+str(D),len(rec)-1,hits
    return 'slots',1,check_slots(n,H,c,y,rec)


def digits(s):
    return tuple(F('0.'+v) for v in s.split())


def check_grid(g,old=None):
    assert 0<=g[0]<g[-1]<F(1,2)
    assert all(a<b for a,b in zip(g,g[1:]))
    if old is None:return
    l,h=old[0],old[-1]
    for x,z in hull(g):
        assert l<=x<=h
        assert (1-2*l)*(1-2*h)*z<=x-2*l*h
        assert all((1-2*u)**2*z>=x-2*u*u for u in old)


def parameters(d,n,j):
    if j==0:
        b=F(d+1-n,d)
        assert F(n,2*n-1)<b<1
        return b,None
    lo,hi=check_branch(d,n,j)
    b=lo if lo==hi else F(int(lo*10**8),10**8)
    assert b>=F(d+1-n,d) and b>F(n,2*n-1)
    p=j+1
    a=F(j*(d-j),d*(d-1))/lo
    c=F(p*(d-p),d*(d-1))/hi
    assert 0<a<c<F(1,2)
    return b,(a,c)


def split_limits(d,n,j,other):
    from preceding import root_bounds
    assert abs(j-other)==1 and j>=1 and other>=1
    assert 2*(max(j,other)+1)<=d and max(j,other)+1<=n
    lo,hi=check_branch(d,n,j)
    # At the envelope beta both neighboring determinants are nonnegative.
    def determinant(b):
        D=d-2*other-1
        delta=F(other*(other+1),d*D)
        return delta*(2*b-1-b/n)-(b*other/D-delta)**2
    assert min(determinant(lo),determinant(hi))>=0
    a=min(j,other)
    def v(i):return F(i*(d-i),d*(d-1))
    x=v(a)/lo
    y=v(a+2)/hi
    l=v(a+1)/hi
    h=v(a+1)/lo
    assert 0<x<l<=h<y<F(1,2)
    return x,y,l,h


def split_row(d,n,j,other,x,y,prior,grid,budget):
    from itertools import product
    a,c,l,h=split_limits(d,n,j,other)
    assert a<=x<l<=h<y<=c and 4<=budget<=d
    g=(x,)+digits(grid)+(y,)
    check_grid(g,prior)
    V=tuple(hull(g)[1:-1])
    left=hull([t for t in g if t<h]+[h])[1:]
    right=hull([l]+[t for t in g if t>l])[:-1]
    for r,marks in enumerate(product(left,right)):
        yield (f'split{r}',1,budget-2,V,marks)


def marked_points(mark):
    if mark is None:return ()
    if isinstance(mark[0],tuple):return mark
    return (mark,)


def plan(d,n,solution):
    """Return low-dimensional subproblems and a checked chain of grids."""
    j,stages,boxes=solution
    b,central=parameters(d,n,j)
    T=(1-b)/(1-b/n)
    sets={}
    prev=None
    assert stages and stages[0][0]==2 and stages[-1][0]<=d+1
    for r,(begin,grid,budget) in enumerate(stages):
        g=(F(0),)+digits(grid)+(T,)
        data(d,n,b,g)
        if prev is not None:check_grid(prev,g)
        prev=g
        end=stages[r+1][0] if r+1<len(stages) else d+2
        assert begin<end and 2<=budget
        for H in range(begin,end):sets[H]=(g,min(d+1-H,budget))
    rows=[]
    # Descending in H permits the right endpoint at weight zero.
    for H in range(d+1,1,-1):
        g,m=sets[H]
        rows.append(('high'+str(H),H,m,tuple(hull(g)[1:-1]),None))
    outer=sets[2][0]
    if central is None:
        grid,budget=boxes
        g=(F(0),)+digits(grid)+(T,)
        check_grid(g,outer)
        assert 2<=budget<=d
        rows.append(('regular',1,budget,tuple(hull(g)[1:-1]),None))
    elif boxes=='equal-ratio':
        from rank_slice import check
        check(d,n,b)
    else:
        x,y=F(0),T
        prior=outer
        for i,(tag,grid,budget) in enumerate(boxes):
            if tag.startswith('split '):
                assert i==len(boxes)-1
                other=int(tag.split()[1])
                rows.extend(split_row(d,n,j,other,x,y,prior,grid,budget))
                return b,rows
            if tag:
                left,right=tag.split()
                a=x if left=='*' else digits(left)[0]
                c=y if right=='*' else digits(right)[0]
            else:a,c=central
            assert x<=a<c<=y and (x<a or c<y) and 3<=budget<=d
            g=(x,)+digits(grid)+(y,)
            check_grid(g,prior)
            V=tuple(hull(g)[1:-1])
            marks=set()
            if x<a:marks.update(hull([t for t in g if t<a]+[a])[1:])
            if c<y:marks.update(hull([c]+[t for t in g if c<t])[:-1])
            if x==0:assert x<a and any(u==v for u,v in marks)
            for r,mark in enumerate(sorted(marks)):
                rows.append((f'layer{i}p{r}',1,budget-1,V,mark))
            prior=g
            x,y=a,c
        assert central[0]<=x<y<=central[1]
    return b,rows


def patterns(row):
    tag,H,m,points,mark=row
    for prof in combinations_with_replacement(points,m):
        yield prof,mark



def key_for(d,n,b,row):
    import hashlib
    token=hashlib.sha256(repr((d,n,b,row)).encode('ascii')).hexdigest()[:16]
    return f'proj{n}_d{d}_{row[0]}_{token}'


def run_row(d,n,b,row,build=False):
    import hashlib
    from time import perf_counter
    key=key_for(d,n,b,row)
    tag,H,m,points,mark=row
    D=d+1-H
    start=perf_counter()
    fast=None
    if build and H==1:
        from projected_binary import Prepared
        fast=Prepared(d,n,b,row)
    def generate(prefix):
        if fast is not None:
            yield from fast.generate(prefix,key)
            return
        from projected_build import solve
        for i,(p,fix) in enumerate(patterns(row)):
            line=next(prefix,None)
            if not line:
                c,y=one(n,b,H,D,p,fix)
                line=solve(n,b,H,c,y)
                if not line:raise ArithmeticError((key,i,Counter(p),fix))
            yield line
    def replay():
        stats=Counter()
        atomcount=laws=0
        with gzip.open(path(key),'rb') as f:
            if fast is not None:
                laws,atomcount=fast.replay(f)
                stats['binary']=laws
            else:
                for p,fix in patterns(row):
                    c,y=one(n,b,H,D,p,fix)
                    kind,num,hits=replay_line(n,b,H,c,y,f.readline())
                    atomcount+=hits
                    laws+=num
                    stats[kind]+=1
                assert not f.read()
        assert stats
        h=hashlib.sha256()
        with path(key).open('rb') as f:
            for buf in iter(lambda:f.read(2**20),b''):h.update(buf)
        print('PASS',key,dict(stats),'laws',laws,'atoms',atomcount,
              's',round(perf_counter()-start,2),flush=True)
        return dict(key=key,sha256=h.hexdigest(),size=path(key).stat().st_size,
                    kinds=dict(stats),profiles=sum(stats.values()),laws=laws,atoms=atomcount)
    if build:
        from resume import write
        return write(key,generate,replay)
    return replay()


def cell(d,n,build=False,only=()):
    if not __debug__:raise RuntimeError('Run without -O')
    from projected_plan import TABLE
    b,rows=plan(d,n,TABLE[d,n])
    assert not set(only)-{row[0] for row in rows}
    records=[]
    for row in rows:
        if only and row[0] not in only:continue
        records.append(run_row(d,n,b,row,build))
    counts={f:sum(rec[f] for rec in records) for f in ('size','profiles','laws','atoms')}
    print('PASS',('partial' if only else 'cell'),d,n,'b',b,counts,flush=True)
    clear()
    fast_low.entries.cache_clear()
    return dict(d=d,n=n,b=str(b),rows=records,**counts)


def main():
    import argparse
    import csv
    from pathlib import Path
    from math import comb
    from projected_plan import TABLE
    cli=argparse.ArgumentParser()
    cli.add_argument('mode',choices=('build','check','plan'))
    cli.add_argument('cases',nargs='+',help='d/n[/tag/...]')
    cli.add_argument('--out',help='create full-cell digest JSON and CSV (check only)')
    opts=cli.parse_args()
    result=[]
    for spec in opts.cases:
        d,n,*tags=spec.split('/')
        d,n=int(d),int(n)
        assert not opts.out or (opts.mode=='check' and not tags)
        if opts.mode=='plan':
            b,rows=plan(d,n,TABLE[d,n])
            for row in rows:
                key=key_for(d,n,b,row)
                print(key,comb(len(row[3])+row[2]-1,row[2]),path(key).is_file())
            continue
        result.append(cell(d,n,opts.mode=='build',tags))
    if opts.out:
        assert len(set((r['d'],r['n']) for r in result))==len(result)
        with Path(opts.out+'.json').open('x',encoding='utf8') as f:
            json.dump(result,f,ensure_ascii=True,indent=1)
        with Path(opts.out+'.csv').open('x',encoding='utf8',newline='') as f:
            writer=csv.DictWriter(f,['d','n','b','profiles','laws','atoms','size'],extrasaction='ignore')
            writer.writeheader()
            writer.writerows(result)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main()
